#include <Rcpp.h>
#include <RcppParallel.h>
#include <algorithm>
#include <functional>

// [[Rcpp::depends(RcppParallel)]]

using namespace Rcpp;
using namespace RcppParallel;

struct FeatureWorker : public Worker {
    const RVector<int> A;
    const RVector<int> C;
    const RVector<int> G;
    const RVector<int> T;
    const RVector<int> refIndex;
    RVector<double> altFraction;
    RVector<double> total;

    FeatureWorker(const IntegerVector& A, const IntegerVector& C,
                  const IntegerVector& G, const IntegerVector& T,
                  const IntegerVector& refIndex,
                  NumericVector& altFraction, NumericVector& total)
        : A(A), C(C), G(G), T(T), refIndex(refIndex),
          altFraction(altFraction), total(total) {}

    void operator()(std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            int counts[4] = {A[i], C[i], G[i], T[i]};
            long long tot = 0;
            for (int b = 0; b < 4; ++b) {
                tot += counts[b];
            }
            total[i] = static_cast<double>(tot);
            int ref = refIndex[i];
            if (tot == 0 || ref < 0 || ref > 3) {
                altFraction[i] = NA_REAL;
            } else {
                long long alt = tot - counts[ref];
                altFraction[i] = static_cast<double>(alt) /
                    static_cast<double>(tot);
            }
        }
    }
};

struct ChannelWorker : public Worker {
    const RVector<int> A;
    const RVector<int> C;
    const RVector<int> G;
    const RVector<int> T;
    const RVector<int> refIndex;
    RMatrix<double> out;

    ChannelWorker(const IntegerVector& A, const IntegerVector& C,
                  const IntegerVector& G, const IntegerVector& T,
                  const IntegerVector& refIndex, NumericMatrix& out)
        : A(A), C(C), G(G), T(T), refIndex(refIndex), out(out) {}

    void operator()(std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i) {
            int counts[4] = {A[i], C[i], G[i], T[i]};
            int ref = refIndex[i];
            if (ref < 0 || ref > 3) {
                for (int col = 0; col < 4; ++col) {
                    out(i, col) = NA_REAL;
                }
                continue;
            }
            int nonref[3];
            int k = 0;
            for (int b = 0; b < 4; ++b) {
                if (b != ref) {
                    nonref[k++] = counts[b];
                }
            }
            std::sort(nonref, nonref + 3, std::greater<int>());
            out(i, 0) = counts[ref];
            out(i, 1) = nonref[0];
            out(i, 2) = nonref[1];
            out(i, 3) = nonref[2];
        }
    }
};

// [[Rcpp::export]]
DataFrame extract_features_cpp(IntegerVector A, IntegerVector C,
                               IntegerVector G, IntegerVector countT,
                               IntegerVector refIndex, int threads = 1) {
    int n = A.size();
    NumericVector alt(n);
    NumericVector total(n);
    if (n > 0) {
        FeatureWorker worker(A, C, G, countT, refIndex, alt, total);
        parallelFor(0, n, worker, 1, threads);
    }
    return DataFrame::create(
        _["x_sum_norm"] = alt,
        _["total"] = total
    );
}

// [[Rcpp::export]]
NumericMatrix extract_channels_cpp(IntegerVector A, IntegerVector C,
                                   IntegerVector G, IntegerVector countT,
                                   IntegerVector refIndex, int threads = 1) {
    int n = A.size();
    NumericMatrix out(n, 4);
    if (n > 0) {
        ChannelWorker worker(A, C, G, countT, refIndex, out);
        parallelFor(0, n, worker, 1, threads);
    }
    colnames(out) = CharacterVector::create("x1", "x2", "x3", "x4");
    return out;
}
