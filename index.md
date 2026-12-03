# SNPSimulatoR

SNPSimulatoR is a package for generative modelling and intelligent
identification of single nucleotide polymorphisms (SNPs) in the human
genome. It counts bases from a BAM file, simulates SNP and non-SNP read
counts, trains classifiers on coverage and the alternative-allele
fraction, and writes the calls to a VCF file.

`collectBasesPileup` builds the frequency table. The parametric
generator defaults to a gamma law and can compare other positive-count
laws. Noise defaults to log-normal and can also be a right-shoulder
normal, Poisson, Gaussian or exponential draw. `loadChr22Callers`
returns six callers fitted on 44,767 HG001 SNVs from the NA12878
chromosome 22 pile-up and the same number of non-SNP sites. The vignette
walks through a 20,000-site window of chromosome 22: summary,
simulation, training, calling and VCF export.

# Contact

<denisiussarnatski@gmail.com> <Yatskou@bsu.by> <Grinev_vv@bsu.by>
