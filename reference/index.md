# Package index

## All functions

- [`SUPPORTED_ACCURACY_METRICS`](https://talvinstrannik.github.io/SNPSimulatoR/reference/SUPPORTED_ACCURACY_METRICS.md)
  :

  Metrics reported by `evaluateCallers`

- [`SUPPORTED_ML_MODELS`](https://talvinstrannik.github.io/SNPSimulatoR/reference/SUPPORTED_ML_MODELS.md)
  :

  Classifiers available to `trainCallers`

- [`SUPPORTED_NOISE`](https://talvinstrannik.github.io/SNPSimulatoR/reference/SUPPORTED_NOISE.md)
  :

  Noise models available to `addNoise`

- [`SUPPORTED_SIM_LAWS`](https://talvinstrannik.github.io/SNPSimulatoR/reference/SUPPORTED_SIM_LAWS.md)
  : Positive-count laws available to the parametric generator

- [`SUPPORTED_SIM_METHODS`](https://talvinstrannik.github.io/SNPSimulatoR/reference/SUPPORTED_SIM_METHODS.md)
  :

  Generators available to `fitSimulation`

- [`addNoise()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/addNoise.md)
  : Add noise to nucleotide counts

- [`asSiteTable()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/asSiteTable.md)
  : Build a site table from a table or a file

- [`callSites()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/callSites.md)
  : Compute a classifier score for each site

- [`chr22Callers`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Callers.md)
  : Callers fitted on chromosome 22

- [`chr22Pileup`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Pileup.md)
  : Chromosome 22 site table

- [`chr22SnpSample`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22SnpSample.md)
  : Extra labelled SNP sites on chromosome 22

- [`chr22Snps`](https://talvinstrannik.github.io/SNPSimulatoR/reference/chr22Snps.md)
  : SNP positions on the chromosome 22 window

- [`collectBasesPileup()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/collectBasesPileup.md)
  : Count A, C, G and T coverage in a BAM file

- [`compareLaws()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/compareLaws.md)
  : Compare positive-count laws by the Akaike information criterion

- [`convertCallsToVcf()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/convertCallsToVcf.md)
  : Convert scored sites to a VCF object

- [`dropUnsupportedSnps()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/dropUnsupportedSnps.md)
  : Drop SNP labels that have no alternative reads

- [`evaluateCallers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/evaluateCallers.md)
  : Evaluate caller accuracy on the held-out test set

- [`exportModels()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/exportModels.md)
  : Write one RDS file per trained caller

- [`extractFeatures()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/extractFeatures.md)
  : Extract coverage and the alternative-allele fraction

- [`fitSimulation()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/fitSimulation.md)
  : Fit a generator for SNP and non-SNP read counts

- [`loadChr22Callers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/loadChr22Callers.md)
  : Load callers fitted on chromosome 22

- [`loadModel()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/loadModel.md)
  :

  Load a caller saved by `saveModel`

- [`plotChannelFit()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotChannelFit.md)
  : Compare observed channels with a sample from a fitted generator

- [`plotLawFit()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotLawFit.md)
  : Plot positive-count laws on an observed channel histogram

- [`plotNoise()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotNoise.md)
  : Compare one base column under several noise models

- [`plotRoc()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotRoc.md)
  : Plot ROC curves for the held-out test set

- [`plotScores()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotScores.md)
  : Plot a histogram of predicted SNP probabilities

- [`plotSnpDensity()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/plotSnpDensity.md)
  : Plot binned coverage and SNP density

- [`saveModel()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/saveModel.md)
  : Save a caller or a training result

- [`simulateSites()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/simulateSites.md)
  : Simulate a frequency table from a fitted generator

- [`summarisePileup()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/summarisePileup.md)
  : Summarise a read-count table

- [`trainCallers()`](https://talvinstrannik.github.io/SNPSimulatoR/reference/trainCallers.md)
  : Train SNP callers and keep a stratified test set
