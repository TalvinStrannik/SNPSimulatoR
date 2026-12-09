# The SNPSimulatoR package: User's manual

Abstract

The package SNPSimulatoR performs generative modelling and intelligent
identification of single nucleotide polymorphisms (SNPs) in the human
genome. The generative model simulates the site coverage of nucleotide
reads in the A, C, G and T channels, based on parametric and
nonparametric methods for determining the probability distributions of
SNP and non-SNP sites from the experimental sequencing data. It takes
into account the statistical correlations between the coverage of the A,
C, G and T channels, and adds predefined noise to the coverage for
testing, comparative analysis and selection of SNP callers. The package
counts the coverage of the nucleotides A, C, G and T from a BAM file,
simulates SNP and non-SNP read counts, trains classifiers on coverage
and the alternative-allele fraction, and returns the calls as a VCF
object.

This document describes the usage of the functions integrated in the
package and is meant to be a reference document for the end user.

The SNPSimulatoR package is version 0.99.0, and the structure of its
functions may still change. Please report potential bugs and
incompatibilities to <denisiussarnatski@gmail.com>.

The generative model simulates the site coverage of nucleotide reads in
the A, C, G and T channels, based on parametric and nonparametric
methods for determining the probability distributions of SNP and non-SNP
sites from the experimental sequencing data. It takes into account the
statistical correlations between those channels, and adds predefined
noise to the coverage for testing, comparative analysis and selection of
SNP callers. Counting, simulation and training can use several processor
cores through the `threads` argument. Canonical contigs are chromosomes
1-22, X, Y, M and MT. The bundled chromosome 22 window, SNP labels and
extra SNP sample are GRCh37 coordinates. The default reference named by
[`collectBasesPileup()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/collectBasesPileup.md)
is `BSgenome.Hsapiens.UCSC.hg19`.

The example of the analysis pipeline has two parts. First, a BAM file
shipped with Rsamtools is counted with
[`collectBasesPileup()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/collectBasesPileup.md),
using a stand-in reference made of A bases, so the call can be run
without a predefined genome package. Second, the manual uses a
20000-site window of the public 10x Genomics NA12878 phased alignment,
`NA12878_phased_possorted_bam.bam` from the 10XGenomics folder at
<https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/>.
The counts use base quality 20, mapping quality 20 and the GRCh37
reference. The BAM is not part of the package. The window is
`chr22:20454899-20634806`. SNP labels are the four HG001 GRCh37
benchmark variants that fall in it. A third site table holds 4000
further labelled SNP sites from the same chromosome. Each has at least
one non-reference read, and none of them falls inside the window, so the
SNP margins can be checked on more labels than the four inside the
window. The window, the labels and the extra SNP sites are the package
data objects `chr22Pileup`, `chr22Snps` and `chr22SnpSample`.
`inst/scripts/make-chr22-example.R` rebuilds them from those public
files. Output files of this manual are written under
[`tempdir()`](https://rdrr.io/r/base/tempfile.html).

## Installing and loading the package

Load the package with the following command:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("SNPSimulatoR")
```

``` r

library("SNPSimulatoR")
```

A full count needs a reference that matches the alignments. The
reference can be a BSgenome package, a BSgenome object, or a named set
of sequences. The default package name is `BSgenome.Hsapiens.UCSC.hg19`,
the GRCh37 assembly. Install that package before conducting a full
experiment:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")
```

## Counting nucleotide bases from a BAM file

[`collectBasesPileup()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/collectBasesPileup.md)
is the start of the analysis pipeline. It piles alignments over the
contigs in the BAM header, over a `GRanges`, or over intervals from a
tab-separated file with columns `seqnames`, `start` and `end`. `bamFile`
may be a file name or a `BamFile`. The return value is a one-sample
`RangedSummarizedExperiment`: assays `A`, `C`, `G` and `T`, and the
reference base on the row ranges. Nothing is written to disk unless
`file` or `postfix` is set. `file` names the CSV path. `postfix` without
`file` writes `<bam>.<postfix>.csv` beside the BAM file.
`workDir = NULL` resolves a relative BAM name or region file from the
current directory. Counted rows are merged in memory: every chunk is
read back into one table, and there is no streaming path. A
chromosome-length pileup needs memory for every counted row. The
chromosome 22 section below uses a 20000-site window.

In the call below, `bamFile` is only a file name. `workDir` is the
directory that contains that file. `gr = "SeqInfo"` means “use every
contig in the BAM header”; any other string is a region file.
`canChr = TRUE` would keep only chromosomes 1-22, X, Y, M and MT, but
this example BAM uses the contig names `seq1` and `seq2`, so filtering
is switched off. `baseq` and `mapq` are the minimum base quality and
mapping quality. Both are 0 here because this BAM stores base qualities
of 0. A typical experiment keeps the defaults of 20. `genome` is the
reference genome used to fill the reference base: a BSgenome package
name, a BSgenome object, or any named set of sequences. `threads = 1`
keeps the pileup in the current R process. A larger value starts a PSOCK
cluster, and that cluster needs this package to be installed. `coverage`
is the minimum total of A, C, G and T. It is omitted here, so every
piled position is kept. A positive number drops sites whose A+C+G+T sum
is below that number. `file` would write the same counts to a CSV path.

``` r

bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
workDir <- tempfile("pileup")
dir.create(workDir)
file.copy(
    c(bam, paste0(bam, ".bai")),
    file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
)
#> [1] TRUE TRUE
info <- Rsamtools::seqinfo(Rsamtools::BamFile(file.path(workDir, "ex1.bam")))
reference <- Biostrings::DNAStringSet(vapply(
    Seqinfo::seqlengths(info),
    function(n) paste(rep("A", n), collapse = ""),
    character(1)
))
names(reference) <- as.character(Seqinfo::seqnames(info))
counted <- collectBasesPileup(
    bamFile = Rsamtools::BamFile(file.path(workDir, "ex1.bam")),
    gr = "SeqInfo",
    canChr = FALSE,
    baseq = 0,
    mapq = 0,
    genome = reference,
    threads = 1,
    workDir = workDir
)
counted
#> class: RangedSummarizedExperiment 
#> dim: 3136 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(3136): seq1:1 seq1:2 ... seq2:1566 seq2:1567
#> rowData names(1): reference
#> colnames(1): ex1
#> colData names(0):
summarisePileup(counted)
#>   chromosome n_sites n_snp depth_min depth_q1 depth_median depth_q3 depth_max
#> 1       seq1    1569    NA         1       27           36       41        63
#> 2       seq2    1567    NA         1       32           43       50        64
#>   alt_site_fraction
#> 1         0.8266412
#> 2         0.6113593
```

On any other experiment the same call points `genome` at the BSgenome
package and leaves the quality filters at their defaults. A region file
replaces `"SeqInfo"` when only part of the genome is needed:

``` r

collectBasesPileup(
    bamFile = "sample.bam",
    gr = "SeqInfo",
    canChr = TRUE,
    baseq = 20,
    mapq = 20,
    coverage = 8,
    genome = "BSgenome.Hsapiens.UCSC.hg19",
    threads = 1,
    workDir = workDir
)
```

The following package functions take that site table. A `data.frame` or
a count file is read by
[`asSiteTable()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/asSiteTable.md).
A `GRanges` is used for the regions passed to
[`collectBasesPileup()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/collectBasesPileup.md)
and for SNP positions, not as another copy of the count table. Passing a
BAM path directly to the later functions is an error: the count table
has to be built first.

## Site table

The chromosome 22 window is the site table `chr22Pileup`: one site per
row, with the reference base and one assay each for A, C, G and T. SNP
positions are the `GRanges` `chr22Snps`.

``` r

data(chr22Pileup)
data(chr22Snps)
summarisePileup(chr22Pileup, chr22Snps)
#>   chromosome n_sites n_snp depth_min depth_q1 depth_median depth_q3 depth_max
#> 1      chr22   20000     4        10       12           17       24       118
#>   alt_site_fraction
#> 1             0.033
```

[`plotSnpDensity()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotSnpDensity.md)
plots mean depth and SNP labels in bins, so a long chromosome does not
become one point per site. `maxBins = 400` is the upper bound on the
number of bins along this window. The default is 2000. Without `target`
the SNP track is zero on bins that contain sites. A bin with no sites is
a grey band, and the line stops at that band. In this window the bands
are positions the coverage filter removed. The table keeps sites with
total coverage of at least 10, so a stretch below that floor is not a
slope in depth or in SNP density.

``` r

plotSnpDensity(chr22Pileup, chr22Snps, maxBins = 400)
```

![](SNPSimulatoR_files/figure-html/density-1.png)

[`dropUnsupportedSnps()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/dropUnsupportedSnps.md)
removes labelled SNP positions that have no non-reference read, because
those sites cannot support an ALT allele. The site table itself is
unchanged. The return value is a `GRanges`. `metadata(kept)$n_dropped`
is the number of labels that were removed. In this window one of the
four labels is removed.

``` r

kept <- dropUnsupportedSnps(chr22Pileup, chr22Snps)
S4Vectors::metadata(kept)$n_dropped
#> [1] 1
length(kept)
#> [1] 3
```

## Simulation modelling

Three generators are fitted separately on SNP and non-SNP sites. The
names are in the vector `SUPPORTED_SIM_METHODS`.

``` r

SUPPORTED_SIM_METHODS
#> [1] "parametric" "empirical"  "bootstrap"
SUPPORTED_SIM_LAWS
#> [1] "gamma"       "weibull"     "normal"      "lognormal"   "exponential"
#> [6] "poisson"     "nbinom"
```

[`fitSimulation()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/fitSimulation.md)
fits SNP sites and non-SNP sites separately. `method` chooses the
generator. `laws` is used only by `method = "parametric"`: the default
`"gamma"` fits a gamma law, a vector of names asks for the lowest Akaike
information criterion (AIC) inside that list, and `"all"` uses every
name in `SUPPORTED_SIM_LAWS`. The candidates are gamma, Weibull, a
normal truncated at zero, log-normal, exponential, zero-truncated
Poisson and zero-truncated negative binomial. `minPositive` is left at
its default of 30: a channel with fewer than 30 non-zero counts stays a
point mass at zero. `lower = NULL` watches for a coverage filter. When
at least five percent of a class has total coverage equal to the
minimum, positive laws for channels that lie on that floor are
left-truncated there, so the simulated counts do not refill the gap the
filter removed. `lower = 0` turns this off, and a positive number forces
the floor. `verbose = FALSE` skips printing the fit results; the objects
are printed explicitly afterwards.

The parametric generator stores each channel as a point mass at zero
plus one positive law. The empirical generator stores the quantile
function of the positive counts. Both link the four nucleotide channels
with a Gaussian copula on the uniform scale the sampler inverts,
including the zero mass. Bootstrap resamples the observed sites and
ignores `laws`. The four nucleotide channels are the reference count and
the three other bases sorted from largest to smallest. The largest
alternate count is placed on a base drawn from the substitutions
observed for that reference.

The window keeps three SNP labels after
[`dropUnsupportedSnps()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/dropUnsupportedSnps.md).
Three labels can show which sites are supported, and they are too few
for a SNP generator. `minPositive` is 30, and the copula needs channels
that vary, so a fit on these three rows warns that a score has zero
standard deviation. `chr22SnpSample` holds 4000 other chromosome 22
sites from the same NA12878 pile-up. Each one is an HG001
single-nucleotide variant with at least one non-reference read, and none
of them falls inside the window. The fits below use the two tables
row-bound with
[`BiocGenerics::rbind()`](https://rdrr.io/pkg/BiocGenerics/man/cbind.html).
The non-SNP class is every window site that is not one of these labels.
The SNP class is the three kept window labels plus the 4000 extra sites,
4003 labelled sites in all.

``` r

data(chr22SnpSample)
snpCounts <- BiocGenerics::rbind(chr22Pileup, chr22SnpSample)
snpLabels <- c(
    GenomicRanges::granges(kept),
    GenomicRanges::granges(SummarizedExperiment::rowRanges(chr22SnpSample))
)
```

``` r

parametric <- fitSimulation(
    snpCounts, snpLabels,
    method = "parametric", laws = "gamma", verbose = FALSE
)
compared <- fitSimulation(
    snpCounts, snpLabels,
    method = "parametric",
    laws = c("gamma", "weibull", "lognormal", "poisson"),
    verbose = FALSE
)
empirical <- fitSimulation(
    snpCounts, snpLabels,
    method = "empirical", verbose = FALSE
)
bootstrap <- fitSimulation(
    snpCounts, snpLabels,
    method = "bootstrap", verbose = FALSE
)
parametric
#> SNP simulation fit
#> Method: parametric
#> Laws: gamma
#> SNP sites: 4003
#>   laws: x1=gamma, x2=gamma, x3=gamma, x4=point
#>   zero mass: 0.301, 0, 0.976, 1
#> Non-SNP sites: 19997
#>   laws: x1=gamma, x2=gamma, x3=point, x4=point
#>   zero mass: 0, 0.967, 1, 1
#>   lower: 10, 0, 0, 0
compared
#> SNP simulation fit
#> Method: parametric
#> Laws: gamma, weibull, lognormal, poisson
#> SNP sites: 4003
#>   laws: x1=gamma, x2=gamma, x3=lognormal, x4=point
#>   zero mass: 0.301, 0, 0.976, 1
#> Non-SNP sites: 19997
#>   laws: x1=gamma, x2=lognormal, x3=point, x4=point
#>   zero mass: 0, 0.967, 1, 1
#>   lower: 10, 0, 0, 0
```

[`plotChannelFit()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotChannelFit.md)
is devoted to visual inspection of the fitting results. `group` selects
SNP sites or non-SNP sites. `n` is the number of sites sampled from the
fit. It does not limit the observed sites: the observed bars use every
site of that class. The vertical axis is the fraction of sites inside
each series, so 2000 simulated sites can be laid over about 20000
observed sites without the observed bars hiding the sample. `seed` fixes
that random sample, so the same figure is produced again. A channel that
is only zero is one bar at zero. That is the usual case for the third
and fourth alleles, because those alleles are absent at nearly every
site. `xmax` limits the read-count axis. The default `NULL` stops each
panel at the 99th percentile of that channel, so a few very deep sites
do not stretch the axis. `Inf` shows every count.

Read the non-SNP panels as follows. Those sites are the window sites,
which keep total coverage of at least 10, so the observed reference
counts (`x1`) start at that floor and are tallest there. The fit reports
that floor as `lower` and samples `x1` from a left-truncated law, and
the simulated bars should start at the same count and follow the
observed tail. `x2` is the largest non-reference count. At a non-SNP
site that count is usually zero, so almost all of the mass is one bar at
zero, with a short tail at 1 or 2. `x3` and `x4` are the third and
fourth alleles. They are zero at nearly every site, so the panel is only
that bar at zero. A histogram of a single value has nothing else to
plot. The observed and simulated bars of a zero channel lie on top of
each other.

The two non-SNP figures can look the same when AIC keeps gamma, which is
the default law.
[`compareLaws()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/compareLaws.md)
returns the AIC of every requested law instead of only the winner.
`delta` is that AIC minus the best finite AIC on the same channel, so
the stored law has `delta` 0 and `selected = TRUE`. A channel with fewer
than `minPositive` positive counts has `status = "point"` and no AIC. A
channel whose positive counts are all equal has `status = "constant"`: a
narrow gamma stands in for a point mass at that count, because the
sampler needs a quantile and there is no variance to estimate.

[`plotLawFit()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotLawFit.md)
plots the observed fraction of sites as bars and the probability each
law assigns to that integer as a line. The line is the law after
truncation and rounding, the same probability the sampler uses. It is
not a second random sample. `comparison` reuses the table above, so the
laws are not fitted again. `xmax` is omitted, so the axis stops at the
99th percentile.

``` r

lawComparison <- compareLaws(
    snpCounts, snpLabels,
    laws = "all", group = "non_snp"
)
lawComparison[
    lawComparison$channel == "x1",
    c("law", "status", "delta", "selected", "lower")
]
#>           law status       delta selected lower
#> 1       gamma fitted    24.53729    FALSE    10
#> 2     weibull fitted    25.51792    FALSE    10
#> 3      normal fitted   292.00056    FALSE    10
#> 4   lognormal fitted    84.04667    FALSE    10
#> 5 exponential fitted   289.09392    FALSE    10
#> 6     poisson fitted 81360.07560    FALSE    10
#> 7      nbinom fitted     0.00000     TRUE    10
```

``` r

plotLawFit(
    snpCounts, snpLabels,
    comparison = lawComparison,
    laws = c("nbinom", "gamma", "weibull"),
    group = "non_snp", channels = "x1"
)
```

![](SNPSimulatoR_files/figure-html/laws-x1-1.png)

In this window the reference channel is left-truncated at 10, which is
why the curves and the bars start there. The negative binomial has the
lowest AIC. Gamma and Weibull are the next two. On the histogram the
three lines lie on top of each other: a gap of a few tens of AIC is
real, and it is still too small to see after the continuous law has been
rounded to an integer.

``` r

plotChannelFit(
    snpCounts, snpLabels, parametric,
    group = "non_snp", n = 2000, seed = 4
)
```

![](SNPSimulatoR_files/figure-html/channels-gamma-1.png)

``` r

plotChannelFit(
    snpCounts, snpLabels, compared,
    group = "non_snp", n = 2000, seed = 4
)
```

![](SNPSimulatoR_files/figure-html/channels-compared-1.png)

The same fit supplies the SNP panels. `group = "snp"` uses the 4003
labelled sites. `n = 2000` samples a simulated SNP set of about that
size. The observed bars still use every labelled site.

On the SNP panels, `x1` is the reference count. About 30% of the
labelled sites have no reference read. That share is printed on the
panel, and the bars are the positive counts, so the tail is not
flattened by the bar at zero. `x2` is the largest non-reference count.
Every labelled site has one, and the simulated bars should follow that
tail. `x3` is mostly zero, with a short positive tail. `x4` has fewer
than `minPositive` positive counts, so it is stored as a point mass at
zero. The one observed non-zero can be placed beside that bar.

``` r

plotChannelFit(
    snpCounts, snpLabels, parametric,
    group = "snp", n = 2000, seed = 4
)
```

![](SNPSimulatoR_files/figure-html/channels-snp-1.png)

The AIC table for the SNP class uses the 4003 labelled sites: the three
window labels that have a non-reference read, and the 4000 sites in
`chr22SnpSample`. `x2` is the largest non-reference count. Every
labelled site has one, so there is no bar at zero.

``` r

snpLaws <- compareLaws(
    snpCounts, snpLabels,
    laws = "all", group = "snp"
)
snpLaws[
    snpLaws$channel == "x2",
    c("law", "status", "delta", "selected")
]
#>            law status       delta selected
#> 8        gamma fitted    31.59253    FALSE
#> 9      weibull fitted   135.61771    FALSE
#> 10      normal fitted   375.35137    FALSE
#> 11   lognormal fitted   151.30087    FALSE
#> 12 exponential fitted   452.14023    FALSE
#> 13     poisson fitted 32315.74102    FALSE
#> 14      nbinom fitted     0.00000     TRUE
```

``` r

plotLawFit(
    snpCounts, snpLabels,
    comparison = snpLaws,
    laws = c("nbinom", "lognormal", "gamma"),
    group = "snp", channels = "x2"
)
```

![](SNPSimulatoR_files/figure-html/laws-x2-1.png)

Negative binomial is the lowest AIC. Gamma stays close to it on the
histogram. The log-normal curve is taller and shorter than the observed
bars.

[`simulateSites()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/simulateSites.md)
samples new sites from any of the three fits. `nSnp` and `nNonSnp` are
the class sizes. `seqname` and `start` are omitted, so the sites lie on
`chr22` from coordinate 1 upward. `data` is a site table and `target` is
a `GRanges` of the simulated SNP sites. `seed` fixes the shuffle and the
bootstrap or copula samples. The summary of the simulated table should
follow the two classes in `parametric`: the window supplies the non-SNP
sites, and the 4003 labelled sites supply the SNP class.

``` r

simulated <- simulateSites(
    parametric,
    nSnp = 400, nNonSnp = 800, seed = 11
)
summarisePileup(simulated$data, simulated$target)
#>   chromosome n_sites n_snp depth_min depth_q1 depth_median depth_q3 depth_max
#> 1      chr22    1200   400         1       13           19       30       157
#>   alt_site_fraction
#> 1            0.3575
```

## Adding noise

[`addNoise()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/addNoise.md)
applies one model from `SUPPORTED_NOISE`. `type = "lognormal"` is the
default: each positive count is multiplied by `exp(sigma * Z)`, a zero
stays zero, and no count becomes negative. `normal_right` adds one
random number from the right shoulder of a normal distribution,
`poisson` adds a Poisson random number, `gaussian` adds a normal random
number and clamps at zero, and `exponential` adds an exponential random
number. `sigma` may be one number or four numbers in A, C, G, T order.
Its meaning depends on `type`: the log-scale standard deviation, the
shoulder standard deviation, the Poisson mean, the Gaussian standard
deviation, or the exponential mean. The same number is therefore not a
matched intensity. `seed` restarts the generator before the random
numbers are taken. A `sigma` of 0 leaves the table unchanged.

[`plotNoise()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotNoise.md)
plots one base column, here `column = "A"`, for the original table and
for each name in `types`. `n` would cap the number of sites; it is
omitted, so the whole simulated table is used. The panels below use a
small log-normal sigma and, separately, an additive sigma of 2.

``` r

SUPPORTED_NOISE
#> [1] "lognormal"    "normal_right" "poisson"      "gaussian"     "exponential"
noisy <- addNoise(simulated$data, sigma = 0.05, type = "lognormal", seed = 11)
counts <- sapply(c("A", "C", "G", "T"), function(base) {
    SummarizedExperiment::assay(noisy, base)[, 1L]
})
range(counts)
#> [1]   0 110
summarisePileup(noisy, simulated$target)
#>   chromosome n_sites n_snp depth_min depth_q1 depth_median depth_q3 depth_max
#> 1      chr22    1200   400         1       13           19       30       166
#>   alt_site_fraction
#> 1            0.3575
```

``` r

plotNoise(
    simulated$data,
    sigma = 0.2, types = "lognormal",
    column = "A", seed = 5
)
```

![](SNPSimulatoR_files/figure-html/noise-log-1.png)

``` r

plotNoise(
    simulated$data,
    sigma = 2,
    types = c("normal_right", "poisson", "gaussian", "exponential"),
    column = "A", seed = 5
)
```

![](SNPSimulatoR_files/figure-html/noise-additive-1.png)

Right-tailed noise can lift a zero. Log-normal noise cannot. That
difference is the reason the models are exposed separately: the same
sites can be studied under each of them.

## Training the machine learning models

The callers see two features.
[`extractFeatures()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/extractFeatures.md)
returns `total`, the sum of the four base counts, and `x_sum_norm`, the
fraction of those counts that do not match the reference. On the
simulated table the SNP sites carry a larger alternative fraction than
the non-SNP sites, which is the contrast the classifiers are asked to
learn.

``` r

features <- extractFeatures(noisy)
noisyRanges <- SummarizedExperiment::rowRanges(noisy)
features$position <- paste0(
    GenomicRanges::seqnames(noisyRanges), ":",
    GenomicRanges::start(noisyRanges)
)
snpAt <- paste0(
    GenomicRanges::seqnames(simulated$target), ":",
    GenomicRanges::start(simulated$target)
)
features$class <- ifelse(features$position %in% snpAt, "SNP", "non-SNP")
head(features)
#>   x_sum_norm total position   class
#> 1  0.5909091    44  chr22:1     SNP
#> 2  0.0000000    17  chr22:2 non-SNP
#> 3  0.0000000    11  chr22:3 non-SNP
#> 4  1.0000000    25  chr22:4     SNP
#> 5  0.0000000    16  chr22:5 non-SNP
#> 6  0.0000000    16  chr22:6 non-SNP
ggplot2::ggplot(features, ggplot2::aes(x = x_sum_norm, fill = class)) +
    ggplot2::geom_histogram(position = "identity", alpha = 0.55, bins = 30) +
    ggplot2::theme_bw() +
    ggplot2::labs(x = "Alternative-allele fraction", y = "Sites", fill = NULL)
```

![](SNPSimulatoR_files/figure-html/features-1.png)

`SUPPORTED_ML_MODELS` lists the six callers: one `rpart` tree, an
L2-loss linear SVC (`LiblineaR` type 2, with a logistic calibration of
the decision value), logistic regression, `randomForest`, `xgboost` and
a network with one hidden layer.
[`trainCallers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/trainCallers.md)
splits each class before fitting. The arguments are:

- `noisy` is the frequency table, and `simulated$target` is the table of
  SNP positions in that table.
- `models` is omitted, so all six callers are trained. Pass a subset,
  for example `models = "log_reg"`, to train one.
- `tune = TRUE` searches a short grid of hyperparameters. `tune = FALSE`
  keeps one fixed parameter set and is the faster choice for a smoke
  test.
- `folds = 3` is the number of stratified cross-validation folds inside
  the training part. The default is 5. The fold count is reduced
  automatically when a class is smaller than `folds`. The selection
  criterion on those folds is the Matthews correlation coefficient. The
  folds are not the numbers reported afterwards.
- `testFraction` is omitted, so it stays at 0.2: 20 percent of each
  class is held out and is never used to choose parameters.
  [`evaluateCallers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/evaluateCallers.md),
  [`plotRoc()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotRoc.md)
  and
  [`plotScores()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotScores.md)
  use only that held-out slice.
- `seed = 11` fixes the split and the search. `verbose = FALSE` does not
  print each model as it is fitted.

[`evaluateCallers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/evaluateCallers.md)
returns Accuracy, Precision, Recall, F1 and MCC on the held-out slice.
[`plotRoc()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotRoc.md)
plots one ROC curve per caller.
[`plotScores()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotScores.md)
plots the histogram of SNP probabilities for the caller named in its
second argument. That histogram is a classifier score, not a
hypothesis-test p-value.

``` r

SUPPORTED_ML_MODELS
#> [1] "rpart"       "SVM"         "log_reg"     "rand_forest" "xgboost"    
#> [6] "nnet"
trained <- trainCallers(
    noisy, simulated$target,
    tune = TRUE, folds = 3, seed = 11, verbose = FALSE
)
evaluateCallers(trained)
#>         model  Accuracy Precision Recall        F1       MCC
#> 1       rpart 0.9833333 0.9750000 0.9750 0.9750000 0.9625000
#> 2         SVM 0.9791667 0.9870130 0.9500 0.9681529 0.9530656
#> 3     log_reg 0.9791667 0.9870130 0.9500 0.9681529 0.9530656
#> 4 rand_forest 0.9791667 0.9746835 0.9625 0.9685535 0.9530202
#> 5     xgboost 0.9791667 0.9629630 0.9750 0.9689441 0.9533127
#> 6        nnet 0.9833333 0.9750000 0.9750 0.9750000 0.9625000
```

``` r

plotRoc(trained)
```

![](SNPSimulatoR_files/figure-html/roc-1.png)

``` r

plotScores(trained, "log_reg")
```

![](SNPSimulatoR_files/figure-html/scores-1.png)

On this simulated contrast the two classes separate clearly, so the
logistic-regression scores are near 0 and 1. A pile-up from a sequencing
experiment is less clean. The same pile-up at the ends appears for the
other five callers.

## Callers trained on chromosome 22

[`loadChr22Callers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/loadChr22Callers.md)
returns the six callers stored in `chr22Callers`. They were fitted on
the bundled site tables. The SNP class is every labelled site with
coverage of at least 10: the three window labels that have a
non-reference read, and the sites in `chr22SnpSample` that also reach
that coverage. That is 3493 sites. The non-SNP class is the same number
of sites drawn from the HG001 v4.2.1 high-confidence regions on
chromosome 22, at positions with no benchmark SNV call. This window
overlaps those regions in only about 16 kb, so the non-SNP sites are
taken from the rest of the chromosome and counted with base quality 20
and mapping quality 20. The features are `total` and `x_sum_norm`, and
the six names are `SUPPORTED_ML_MODELS`.

The callers are tuned by cross-validated MCC on the same grid as
[`trainCallers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/trainCallers.md),
with five folds. The random forest is stored with 100 trees, one
candidate feature at each split and a terminal node of 5 sites. The
threshold is 0.5. On the held-out fifth of this sample every caller has
a Matthews correlation of 0.996.

The SVM is an L2-loss linear SVC. LiblineaR returns a probability only
for its logistic models, so this caller calibrates the decision value
with a logistic regression and stores the centering and scaling of
`total` and `x_sum_norm`. The object is an `SNPModel`, so
[`callSites()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/callSites.md)
and
[`convertCallsToVcf()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/convertCallsToVcf.md)
take it as they take a model from
[`trainCallers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/trainCallers.md).

``` r

chr22Caller <- loadChr22Callers("log_reg")
chr22Caller
#> SNP caller
#> Model: log_reg
#> Features: x_sum_norm, total
#> Threshold: 0.5
chr22Scores <- callSites(chr22Pileup, chr22Caller, probability = TRUE)
summary(SummarizedExperiment::rowData(chr22Scores)$ML_Prediction)
#>      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
#> 0.0001509 0.0011249 0.0013369 0.0091782 0.0014575 1.0000000
```

## Calling and VCF

[`callSites()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/callSites.md)
computes a score for a site table with one stored model.
`probability = FALSE`, the default, stores the class 0 or 1 in
`ML_Prediction`. `probability = TRUE` stores the SNP probability there
instead. Either way, the probability is also stored in `ML_Probability`.
`threshold` is omitted, so the cut stored in the model is used, which is
0.5. Here the chromosome 22 window is processed with the logistic
regression trained on the simulated table. The first number below is the
size of the call set at probability 0.5. The next two are how many of
those calls were among the cleaned labels, and how many cleaned labels
there were.

[`convertCallsToVcf()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/convertCallsToVcf.md)
converts each called site that has an alternative allele into a
`CollapsedVCF`. `file` is omitted by default, so nothing is written.
Passing a file name writes that object with
[`VariantAnnotation::writeVcf()`](https://rdrr.io/pkg/VariantAnnotation/man/writeVcf-methods.html),
and `.vcf` is added when it is missing. `vcfDir` is the output
directory. An absolute path, such as
[`tempdir()`](https://rdrr.io/r/base/tempfile.html), is used as given. A
relative `vcfDir` is resolved inside `workDir`, and both default to the
current directory when they are omitted. `score` is omitted. With
`phred = TRUE`, `QUAL` is the Phred quality of `ML_Probability` when
that column is present, and of `ML_Prediction` otherwise:
`-10 * log10(1 - p)`. A probability of 1 is stored as 100.
`phred = FALSE` copies `ML_Prediction` unchanged, so a class label stays
0 or 1. `INFO` carries depth (`DP`), the total alternative support
(`MMsum`) and the per-allele support (`MM`).

``` r

scores <- callSites(chr22Pileup, trained$models$log_reg, probability = TRUE)
called <- scores[SummarizedExperiment::rowData(scores)$ML_Prediction >= 0.5, ]
nrow(called)
#> [1] 63
calledAt <- paste0(
    GenomicRanges::seqnames(called), ":", GenomicRanges::start(called)
)
sum(calledAt %in% paste0(
    GenomicRanges::seqnames(kept), ":", GenomicRanges::start(kept)
))
#> [1] 3
length(kept)
#> [1] 3
vcfPath <- file.path(tempdir(), "chr22_log_reg.vcf")
vcf <- convertCallsToVcf(called, vcfPath)
vcf
#> class: CollapsedVCF 
#> dim: 63 0 
#> rowRanges(vcf):
#>   GRanges with 4 metadata columns: REF, ALT, QUAL, FILTER
#> info(vcf):
#>   DataFrame with 3 columns: DP, MMsum, MM
#> info(header(vcf)):
#>          Number Type    Description                                           
#>    DP    1      Integer Read depth                                            
#>    MMsum 1      Integer Number of supporting reads for alternative alleles    
#>    MM    A      Integer Number of supporting reads for each alternative allele
#> geno(vcf):
#>   List of length 0:
readLines(vcfPath, n = 8)
#> [1] "##fileDate=20261209"                                                                                        
#> [2] "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">"                                            
#> [3] "##INFO=<ID=MMsum,Number=1,Type=Integer,Description=\"Number of supporting reads for alternative alleles\">" 
#> [4] "##INFO=<ID=MM,Number=A,Type=Integer,Description=\"Number of supporting reads for each alternative allele\">"
#> [5] "##contig=<ID=chr22>"                                                                                        
#> [6] "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"                                                              
#> [7] "chr22\t20457067\tchr22:20457067_A/G\tA\tG\t5.3852\t.\tDP=13;MMsum=2;MM=2"                                   
#> [8] "chr22\t20457204\tchr22:20457204_G/A\tG\tA\t70.1225\t.\tDP=12;MMsum=6;MM=6"
```

[`saveModel()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/saveModel.md)
writes one caller, including the feature order and the threshold, as one
RDS file.
[`loadModel()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/loadModel.md)
reads that file back into an `SNPModel`.
[`exportModels()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/exportModels.md)
does the same for every caller that was trained: `rpart.rds`, `SVM.rds`,
`log_reg.rds`, `rand_forest.rds`, `xgboost.rds` and `nnet.rds`. The six
files are the same kind of object. Any of them can be passed to
[`loadModel()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/loadModel.md)
and then to
[`callSites()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/callSites.md).

``` r

modelFile <- saveModel(
    trained$models$log_reg, tempfile(fileext = ".rds")
)
restored <- loadModel(modelFile)
exportDir <- tempfile("models")
dir.create(exportDir)
written <- exportModels(trained, exportDir)
nnetFile <- file.path(exportDir, "nnet.rds")
list.files(exportDir)
#> [1] "log_reg.rds"     "nnet.rds"        "rand_forest.rds" "rpart.rds"      
#> [5] "SVM.rds"         "xgboost.rds"
loaded <- loadModel(nnetFile)
loaded
#> SNP caller
#> Model: nnet
#> Features: x_sum_norm, total
#> Threshold: 0.5
#> Parameters: size=4, decay=0.01
```

## Citation

If you use SNPSimulatoR in a scientific publication, cite the package
and the article. `citation("SNPSimulatoR")` prints both records from
`inst/CITATION`.

``` r

citation("SNPSimulatoR")
#> To cite SNPSimulatoR in publications use:
#> 
#>   Sarnatski, D. D., Yatskou, M. M. and Grinev, V. V. (2026).
#>   SNPSimulatoR: Simulate SNP Pileups and Train SNP Callers. Belarusian
#>   State University. R package version 0.99.0.
#>   https://github.com/TalvinStrannik/SNPSimulatoR
#> 
#>   Yatskou, M. M., Sarnatski, D. D., Skakun, V. V., Grinev, V. V.
#>   (2025). Software complex for simulation modelling of single
#>   nucleotide genetic polymorphism sites. Informatika, 22(2), 81-94.
#>   https://doi.org/10.37661/1816-0301-2025-22-2-81-94
#> 
#> To see these entries in BibTeX format, use 'print(<citation>,
#> bibtex=TRUE)', 'toBibtex(.)', or set
#> 'options(citation.bibtex.max=999)'.
```

## References

Yatskou M. M., Apanasovich V. V., Grinev V. V. Simulation modelling of
single nucleotide genetic polymorphisms. Journal of the Belarusian State
University. Mathematics and Informatics. 2024;2:104-112. Available at:
<https://journals.bsu.by/index.php/mathematics/en/article/view/6114>
(accessed 03.12.2026).

Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V.
Identification of single nucleotide genetic polymorphism sites using
machine learning methods. Advances in Transdisciplinary Engineering,
2023, vol. 42, pp. 1031-1037.

Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V. Simulation
modelling for machine learning identification of single nucleotide
polymorphisms in human genomes. Pattern Recognition and Information
Processing (PRIP’2023): Proceedings of the 16th International
Conference, Minsk, 17-19 October 2023. Minsk, Belarusian State
University, 2023, pp. 49-53.

Yatskou M. M., Sarnatski D. D., Skakun V. V., Grinev V. V. Software
complex for simulation modelling of single nucleotide genetic
polymorphism sites. Informatika \[Informatics\], 2025, vol. 22, no. 2,
pp. 81-94 (In Russ.). DOI: 10.37661/1816-0301-2025-22-2-81-94.

Yatskou M. M., Smolyakova E. V., Skakun V. V., Grinev V. V. R-package
SNPSimulatoR for modelling single nucleotide genetic polymorphism sites.
Kvantovaya elektronika: materialy XIV Mezhdunarodnoj
nauchno-tehnicheskoj konferencii, Minsk, 21-23 noyabrya 2023 g.
\[Quantum Electronics: Proceedings of the XIV International Scientific
and Practical Conference, Minsk, 21-23 November 2023\]. Minsk,
Belorusskij gosudarstvennyj universitet, 2023, pp. 510-515 (In Russ.).

Sarnatski D. D., Yatskou M. M., Grinev V. V. Simulation model of
generation of single nucleotide polymorphism sites in human DNA
molecules. Kompyuternye tehnologii i analiz dannyh (CTDA’2024):
materialy IV Mezhdunarodnoj nauchno-prakticheskoj konferencii, Minsk,
25-26 aprelya 2024 g. \[Computer Technologies and Data Analysis
(CTDA’2024): Proceedings of the IV International Scientific Conference,
Minsk, 25-26 April 2024\]. Minsk, Belorusskij gosudarstvennyj
universitet, 2024, pp. 265-268 (In Russ.).

Sarnatski D. D., Yatskou M. M., Grinev V. V. Study of the
informativeness of nucleotide site features in determining genetic
polymorphisms using machine learning methods. Informacionnye tehnologii
i sistemy (ITS 2024): materialy Mezhdunarodnoj nauchnoj konferencii,
Minsk, 20 noyabrya 2024 g. \[Information Technologies and Systems 2024
(ITS 2024): Proceedings of the International Scientific Conference,
Minsk, 20 November 2024\]. Minsk, Belorusskij gosudarstvennyj
universitet informatiki i radioelektroniki, 2024, pp. 69-70 (In Russ.).

Yatskou M. M., Sarnatski D. D., Skakun V. V., Grinev V. V. Web
application for generative modelling and intelligent identification of
single nucleotide polymorphisms in the human genome. Prikladnye problemy
optiki, informatiki, radiofiziki, aerokosmicheskih tehnologij i fiziki
kondensirovannogo sostoyaniya: materialy VIII Mezhdunarodnoj
nauchno-prakticheskoj konferencii, Minsk, 22-23 maya 2025 g. \[Applied
Problems of Optics, Informatics, Radiophysics, Aerospace Technologies
and Condensed Matter Physics: Proceedings of the VIII International
Scientific and Practical Conference, Minsk, 22-23 May 2025\]. Minsk,
StroyMediaProekt, 2025, pp. 169-171 (In Russ.).

Sarnatski D. D., Yatskou M. M., Grinev V. V. Simulation modelling of
single nucleotide genetic polymorphism sites in DNA molecules.
Kvantovaya elektronika: materialy XV Mezhdunarodnoj nauchno-tehnicheskoj
konferencii, Minsk, 18-20 noyabrya 2025 g. \[Quantum Electronics:
Proceedings of the XV International Scientific and Technical Conference,
Minsk, 18-20 November 2025\]. Minsk, Belorusskij gosudarstvennyj
universitet, 2025, pp. 448-453 (In Russ.).

Sarnatski D. D. Development and software implementation of algorithms
for modelling and intelligent analysis of single nucleotide genetic
polymorphism sites. 82-ya nauchnaya konferenciya studentov i aspirantov
Belorusskogo gosudarstvennogo universiteta. Chast 1, Minsk, 12-24 maya
2025 g. \[82nd Scientific Conference of Students and Postgraduates of
Belarusian State University. Part 1, Minsk, 12-24 May 2025\]. Minsk,
Belorusskij gosudarstvennyj universitet, 2025, pp. 467-470 (In Russ.).

Yatskou M. M., Sarnatski D. D., Skakun V. V., Grinev V. V. SNPSimulatoR:
the computational pipeline for modelling and identification of
single-nucleotide genetic polymorphism sites in human DNA molecules with
generative simulation modelling method. \[Electronic resource\]. 2025.
Available at: <https://dsa-cm.shinyapps.io/SNPSimulatoR> (accessed
28.11.2026).

## Session information

``` r

sessionInfo()
#> R version 4.6.2 (2026-10-29)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] SNPSimulatoR_0.99.0 BiocStyle_2.40.0   
#> 
#> loaded via a namespace (and not attached):
#>   [1] tidyselect_1.2.1            dplyr_1.2.1                
#>   [3] farver_2.1.2                blob_1.3.0                 
#>   [5] Biostrings_2.80.2           S7_1.0.1                   
#>   [7] bitops_1.1-0                RCurl_1.98-1.20            
#>   [9] fastmap_1.2.0               VariantAnnotation_1.58.0   
#>  [11] GenomicAlignments_1.48.0    pROC_1.19.1                
#>  [13] XML_3.99-0.25               digest_0.6.39              
#>  [15] rpart_4.1.27                lifecycle_1.0.5            
#>  [17] KEGGREST_1.52.2             RSQLite_3.54.1             
#>  [19] magrittr_2.0.5              compiler_4.6.2             
#>  [21] rlang_1.3.0                 sass_0.5.0                 
#>  [23] tools_4.6.2                 yaml_2.3.12                
#>  [25] data.table_1.18.6.1         rtracklayer_1.72.0         
#>  [27] knitr_1.52                  S4Arrays_1.12.1            
#>  [29] labeling_0.4.3              curl_8.2.0                 
#>  [31] bit_4.6.0                   xgboost_3.2.1.1            
#>  [33] DelayedArray_0.38.2         LiblineaR_2.50-2           
#>  [35] RColorBrewer_1.1-3          abind_1.4-8                
#>  [37] BiocParallel_1.46.0         withr_3.0.3                
#>  [39] BiocGenerics_0.58.1         desc_1.4.3                 
#>  [41] nnet_7.3-21                 grid_4.6.2                 
#>  [43] stats4_4.6.2                ggplot2_4.0.5              
#>  [45] scales_1.4.0                MASS_7.3-66                
#>  [47] SummarizedExperiment_1.42.0 cli_3.6.6                  
#>  [49] rmarkdown_2.32              crayon_1.5.3               
#>  [51] ragg_1.5.2                  generics_0.1.4             
#>  [53] otel_0.3.0                  RcppParallel_6.2.1         
#>  [55] rjson_0.2.23                httr_1.4.9                 
#>  [57] DBI_1.4.0                   cachem_1.1.0               
#>  [59] parallel_4.6.2              AnnotationDbi_1.74.0       
#>  [61] restfulr_0.0.17             BiocManager_1.30.27        
#>  [63] XVector_0.52.0              matrixStats_1.5.0          
#>  [65] vctrs_0.7.3                 Matrix_1.7-6               
#>  [67] jsonlite_2.0.0              bookdown_0.48              
#>  [69] IRanges_2.46.0              S4Vectors_0.50.3           
#>  [71] bit64_4.8.6                 systemfonts_1.3.5          
#>  [73] GenomicFeatures_1.64.0      jquerylib_0.1.4            
#>  [75] glue_1.8.1                  pkgdown_2.2.1              
#>  [77] codetools_0.2-20            gtable_0.3.6               
#>  [79] BiocIO_1.22.0               GenomicRanges_1.64.0       
#>  [81] tibble_3.3.1                pillar_1.11.1              
#>  [83] htmltools_0.5.9             Seqinfo_1.2.0              
#>  [85] randomForest_4.7-1.2        BSgenome_1.80.0            
#>  [87] R6_2.6.1                    textshaping_1.1.0          
#>  [89] evaluate_1.0.5              lattice_0.23-1             
#>  [91] Biobase_2.72.0              cigarillo_1.2.1            
#>  [93] png_0.1-9                   Rsamtools_2.28.0           
#>  [95] memoise_2.0.1               bslib_0.12.0               
#>  [97] Rcpp_1.1.2                  SparseArray_1.12.3         
#>  [99] xfun_0.63                   fs_2.1.0                   
#> [101] MatrixGenerics_1.24.0       pkgconfig_2.0.3
```
