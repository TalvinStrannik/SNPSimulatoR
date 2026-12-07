# SNPSimulatoR

SNPSimulatoR counts A, C, G and T coverage in a human BAM file,
simulates SNP and non-SNP read counts, trains classifiers on coverage
and the alternative-allele fraction, and returns the calls as a VCF
object. Counting, simulation and training can use several processor
cores. Canonical contigs are chromosomes 1-22, X, Y, M and MT. The
bundled chromosome 22 example uses GRCh37 coordinates.

# Install

``` r

if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("SNPSimulatoR")
```

`collectBasesPileup` builds the frequency table. The parametric
generator defaults to a gamma law and can compare other positive-count
laws. Noise defaults to log-normal and can also be a right-shoulder
normal, Poisson, Gaussian or exponential draw. `loadChr22Callers`
returns six callers fitted on 3493 HG001 SNVs from the NA12878
chromosome 22 pile-up and the same number of high-confidence non-SNP
sites. The vignette walks through a 20000-site window of chromosome 22:
summary, simulation, training, calling and VCF export.

# Contact

<denisiussarnatski@gmail.com> <Yatskou@bsu.by> <Grinev_vv@bsu.by>
