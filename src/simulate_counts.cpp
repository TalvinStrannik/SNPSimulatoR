#include <Rcpp.h>
#include <RcppParallel.h>
#include <boost/math/distributions/gamma.hpp>
#include <boost/math/distributions/negative_binomial.hpp>
#include <boost/math/distributions/poisson.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

// [[Rcpp::depends(RcppParallel, BH)]]

using namespace Rcpp;
using namespace RcppParallel;

namespace {

// Peter J Acklam's rational approximation, public domain
double qnorm_acklam(double p) {
    static const double a1 = -3.969683028665376e+01;
    static const double a2 = 2.209460984245205e+02;
    static const double a3 = -2.759285104469687e+02;
    static const double a4 = 1.383577518672690e+02;
    static const double a5 = -3.066479806614716e+01;
    static const double a6 = 2.506628277459239e+00;
    static const double b1 = -5.447609879822406e+01;
    static const double b2 = 1.615858368580409e+02;
    static const double b3 = -1.556989798598866e+02;
    static const double b4 = 6.680131188771972e+01;
    static const double b5 = -1.328068155288572e+01;
    static const double c1 = -7.784894002430293e-03;
    static const double c2 = -3.223964580411365e-01;
    static const double c3 = -2.400758277161838e+00;
    static const double c4 = -2.549732539343734e+00;
    static const double c5 = 4.374664141464968e+00;
    static const double c6 = 2.938163982698783e+00;
    static const double d1 = 7.784695709041462e-03;
    static const double d2 = 3.224671290700398e-01;
    static const double d3 = 2.445134137142996e+00;
    static const double d4 = 3.754408661907416e+00;
    const double plow = 0.02425;
    const double phigh = 1.0 - plow;
    if (p < plow) {
        double q = std::sqrt(-2.0 * std::log(p));
        return (((((c1 * q + c2) * q + c3) * q + c4) * q + c5) * q + c6) /
            ((((d1 * q + d2) * q + d3) * q + d4) * q + 1.0);
    }
    if (p > phigh) {
        double q = std::sqrt(-2.0 * std::log(1.0 - p));
        return -(((((c1 * q + c2) * q + c3) * q + c4) * q + c5) * q + c6) /
            ((((d1 * q + d2) * q + d3) * q + d4) * q + 1.0);
    }
    double q = p - 0.5;
    double r = q * q;
    return (((((a1 * r + a2) * r + a3) * r + a4) * r + a5) * r + a6) * q /
        (((((b1 * r + b2) * r + b3) * r + b4) * r + b5) * r + 1.0);
}

double pnorm_std(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}

double clamp_prob(double p) {
    if (p < 1e-12) {
        return 1e-12;
    }
    if (p > 1.0 - 1e-12) {
        return 1.0 - 1e-12;
    }
    return p;
}

double mix_lower(double p, double cdf_at_cut) {
    if (!std::isfinite(cdf_at_cut) || cdf_at_cut <= 0.0) {
        return p;
    }
    if (cdf_at_cut >= 1.0) {
        return p;
    }
    return clamp_prob(cdf_at_cut + p * (1.0 - cdf_at_cut));
}

double round_positive(double x) {
    if (!std::isfinite(x) || x <= 0) {
        return 1.0;
    }
    if (x > 2147483646.0) {
        x = 2147483646.0;
    }
    double rounded = std::round(x);
    if (rounded < 1.0) {
        rounded = 1.0;
    }
    return rounded;
}

struct PositiveLaw {
    int family;
    double p1;
    double p2;
    double lo;
    const std::vector<double>* values;
    const std::vector<double>* cdf;
};

// Smallest integer k with cdf(k) >= p
// Boost's discrete quantile skips integers under its default rounding
template <typename Dist>
double discrete_left_inverse(const Dist& dist, double p) {
    if (boost::math::cdf(dist, 0.0) >= p) {
        return 0.0;
    }
    double lo = 0.0;
    double hi = 1.0;
    int guard = 0;
    while (boost::math::cdf(dist, hi) < p && hi < 1.0e7 && guard < 80) {
        hi = hi * 2.0 + 8.0;
        ++guard;
    }
    while (hi - lo > 0.5) {
        double mid = std::floor((lo + hi) * 0.5);
        if (mid <= lo) {
            break;
        }
        if (boost::math::cdf(dist, mid) >= p) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return hi;
}

// Draw from a Poisson or negative binomial conditioned on X >= cut + 1
// cut 0 is the zero-truncated law stored for those families
template <typename Dist>
double truncated_discrete_draw(const Dist& dist, double p, double cut) {
    double mass_below = boost::math::cdf(dist, cut);
    if (!std::isfinite(mass_below) || mass_below < 0.0) {
        mass_below = 0.0;
    }
    if (mass_below >= 1.0) {
        return cut + 1.0;
    }
    double p_use = mass_below + p * (1.0 - mass_below);
    if (p_use >= 1.0) {
        p_use = 1.0 - 1e-15;
    }
    double draw = discrete_left_inverse(dist, p_use);
    if (draw < cut + 1.0) {
        draw = cut + 1.0;
    }
    return draw;
}

// The positive-count draw used by the sampler, after the zero mass is removed
double positive_draw(const PositiveLaw& law, double p) {
    if (law.family == 0) {
        return 0.0;
    }
    p = clamp_prob(p);
    double lo = law.lo;
    if (law.family == 4) {
        const std::vector<double>& values = *law.values;
        const std::vector<double>& cdf = *law.cdf;
        if (values.empty()) {
            return 0.0;
        }
        std::vector<double>::const_iterator it =
            std::lower_bound(cdf.begin(), cdf.end(), p);
        if (it == cdf.end()) {
            return values.back();
        }
        return values[static_cast<std::size_t>(it - cdf.begin())];
    }
    double x = 0.0;
    if (law.family == 1) {
        double scale = 1.0 / law.p2;
        boost::math::gamma_distribution<double> dist(law.p1, scale);
        double p_use = p;
        if (lo > 0.0) {
            double cut = lo - 0.5;
            if (cut > 0.0) {
                p_use = mix_lower(p, boost::math::cdf(dist, cut));
            }
        }
        x = boost::math::quantile(dist, p_use);
    } else if (law.family == 2) {
        double p_use = p;
        if (lo > 0.0) {
            double cut = lo - 0.5;
            if (cut > 0.0) {
                double f = 1.0 - std::exp(
                    -std::pow(cut / law.p2, law.p1)
                );
                p_use = mix_lower(p, f);
            }
        }
        x = law.p2 * std::pow(-std::log(1.0 - p_use), 1.0 / law.p1);
    } else if (law.family == 3) {
        double cut = lo > 0.0 ? lo - 0.5 : 0.0;
        double alpha = pnorm_std((cut - law.p1) / law.p2);
        double uu = mix_lower(p, alpha);
        x = law.p1 + law.p2 * qnorm_acklam(uu);
    } else if (law.family == 5) {
        double p_use = p;
        if (lo > 0.0) {
            double cut = lo - 0.5;
            if (cut > 0.0) {
                double z = (std::log(cut) - law.p1) / law.p2;
                p_use = mix_lower(p, pnorm_std(z));
            }
        }
        x = std::exp(law.p1 + law.p2 * qnorm_acklam(p_use));
    } else if (law.family == 6) {
        double p_use = p;
        if (lo > 0.0) {
            double cut = lo - 0.5;
            if (cut > 0.0) {
                double f = 1.0 - std::exp(-law.p1 * cut);
                p_use = mix_lower(p, f);
            }
        }
        x = -std::log(1.0 - p_use) / law.p1;
    } else if (law.family == 7 || law.family == 8) {
        double cut = 0.0;
        if (lo > 1.0) {
            cut = std::floor(lo) - 1.0;
        }
        if (law.family == 7) {
            boost::math::poisson_distribution<double> dist(law.p1);
            return truncated_discrete_draw(dist, p, cut);
        }
        boost::math::negative_binomial_distribution<double> dist(
            law.p1, law.p2
        );
        return truncated_discrete_draw(dist, p, cut);
    }
    x = round_positive(x);
    if (lo > 0.0 && x < lo) {
        x = lo;
    }
    return x;
}

double positive_cdf(const PositiveLaw& law, double k) {
    double lo = 0.0;
    double hi = 1.0;
    for (int step = 0; step < 55; ++step) {
        double mid = (lo + hi) / 2.0;
        if (positive_draw(law, mid) <= k) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return lo;
}

}  // namespace

struct CountWorker : public Worker {
    const int nCholesky;
    std::vector<double> chol;
    std::vector<double> zeroProb;
    std::vector<int> family;
    std::vector<double> param1;
    std::vector<double> param2;
    std::vector<double> lower;
    std::vector<std::vector<double>> empValues;
    std::vector<std::vector<double>> empCdf;
    const uint64_t seed;
    RMatrix<double> out;

    CountWorker(const NumericMatrix& cholesky, const NumericVector& zeroProb,
                const IntegerVector& family, const NumericVector& param1,
                const NumericVector& param2, const NumericVector& lower,
                const List& empValues, const List& empCdf, double seed,
                NumericMatrix& out)
        : nCholesky(cholesky.nrow()),
          chol(cholesky.begin(), cholesky.end()),
          zeroProb(zeroProb.begin(), zeroProb.end()),
          family(family.begin(), family.end()),
          param1(param1.begin(), param1.end()),
          param2(param2.begin(), param2.end()),
          lower(lower.begin(), lower.end()),
          empValues(4),
          empCdf(4),
          seed(static_cast<uint64_t>(seed)),
          out(out) {
        for (int j = 0; j < 4; ++j) {
            NumericVector values = empValues[j];
            NumericVector cdf = empCdf[j];
            this->empValues[j].assign(values.begin(), values.end());
            this->empCdf[j].assign(cdf.begin(), cdf.end());
        }
    }

    double cholAt(int row, int col) const {
        // NumericMatrix iterators are column-major
        return chol[row + nCholesky * col];
    }

    double invert(int j, double u) const {
        double zmass = zeroProb[j];
        if (family[j] == 0 || zmass >= 1.0) {
            return 0.0;
        }
        if (u < zmass) {
            return 0.0;
        }
        double p = clamp_prob((u - zmass) / (1.0 - zmass));
        double lo = (j < static_cast<int>(lower.size())) ? lower[j] : 0.0;
        PositiveLaw law{
            family[j], param1[j], param2[j], lo, &empValues[j], &empCdf[j]
        };
        return positive_draw(law, p);
    }

    void operator()(std::size_t begin, std::size_t end) {
        std::normal_distribution<double> normal(0.0, 1.0);
        for (std::size_t i = begin; i < end; ++i) {
            // The row index, not the chunk start, so the draw does not
            // depend on how parallelFor splits the range
            std::mt19937_64 rng(
                seed + static_cast<uint64_t>(i) * 0x9E3779B97F4A7C15ULL
            );
            double z[4];
            for (int j = 0; j < 4; ++j) {
                z[j] = normal(rng);
            }
            for (int j = 0; j < 4; ++j) {
                double latent = 0.0;
                for (int k = 0; k <= j; ++k) {
                    latent += z[k] * cholAt(k, j);
                }
                double u = clamp_prob(pnorm_std(latent));
                out(i, j) = invert(j, u);
            }
        }
    }
};

// [[Rcpp::export]]
NumericMatrix simulate_counts_cpp(int n, NumericMatrix cholesky,
                                  NumericVector zeroProb, IntegerVector family,
                                  NumericVector param1, NumericVector param2,
                                  NumericVector lower, List empValues,
                                  List empCdf, double seed, int threads = 1) {
    NumericMatrix out(n, 4);
    if (n > 0) {
        CountWorker worker(
            cholesky, zeroProb, family, param1, param2, lower,
            empValues, empCdf, seed, out
        );
        parallelFor(0, n, worker, 1, threads);
    }
    colnames(out) = CharacterVector::create("x1", "x2", "x3", "x4");
    return out;
}

// [[Rcpp::export]]
DataFrame channels_to_bases_cpp(NumericMatrix counts,
                                CharacterVector reference) {
    int n = counts.nrow();
    IntegerVector A(n), C(n), G(n), T(n);
    for (int i = 0; i < n; ++i) {
        std::string ref = Rcpp::as<std::string>(reference[i]);
        int dest[4] = {0, 0, 0, 0};
        int nonref = 0;
        const char* bases = "ACGT";
        for (int b = 0; b < 4; ++b) {
            if (ref.size() == 1 && ref[0] == bases[b]) {
                dest[b] = static_cast<int>(counts(i, 0));
            } else {
                dest[b] = static_cast<int>(counts(i, 1 + nonref));
                ++nonref;
            }
        }
        A[i] = dest[0];
        C[i] = dest[1];
        G[i] = dest[2];
        T[i] = dest[3];
    }
    return DataFrame::create(
        _["reference"] = reference,
        _["A"] = A,
        _["C"] = C,
        _["G"] = G,
        _["T"] = T
    );
}

// [[Rcpp::export]]
NumericVector sampler_positive_pmf_cpp(NumericVector ks, int family,
                                       double p1, double p2, double lower,
                                       NumericVector empValues,
                                       NumericVector empCdf) {
    std::vector<double> values(empValues.begin(), empValues.end());
    std::vector<double> cdf(empCdf.begin(), empCdf.end());
    PositiveLaw law{family, p1, p2, lower, &values, &cdf};
    NumericVector out(ks.size());
    for (int i = 0; i < ks.size(); ++i) {
        double k = ks[i];
        if (!std::isfinite(k)) {
            out[i] = NA_REAL;
            continue;
        }
        double upper = positive_cdf(law, k);
        double below = k <= 0.0 ? 0.0 : positive_cdf(law, k - 1.0);
        double prob = upper - below;
        out[i] = prob > 0.0 ? prob : 0.0;
    }
    return out;
}

// [[Rcpp::export]]
NumericVector sampler_positive_cdf_cpp(NumericVector ks, int family,
                                       double p1, double p2, double lower,
                                       NumericVector empValues,
                                       NumericVector empCdf) {
    std::vector<double> values(empValues.begin(), empValues.end());
    std::vector<double> cdf(empCdf.begin(), empCdf.end());
    PositiveLaw law{family, p1, p2, lower, &values, &cdf};
    NumericVector out(ks.size());
    for (int i = 0; i < ks.size(); ++i) {
        if (!std::isfinite(ks[i])) {
            out[i] = NA_REAL;
        } else {
            out[i] = positive_cdf(law, ks[i]);
        }
    }
    return out;
}
