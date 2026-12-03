# Count A, C, G and T coverage in a BAM file

Count A, C, G and T read coverage at piled positions and write the
counts to a CSV file.

## Usage

``` r
collectBasesPileup(
  bamDir = NULL,
  bamFile,
  gr = "SeqInfo",
  canChr = TRUE,
  depth = 1e+06,
  baseq = 20,
  mapq = 20,
  coverage = NULL,
  genome = "BSgenome.Hsapiens.UCSC.hg38",
  tmpDir = tempdir(),
  postfix = NULL,
  threads = 1L,
  workDir = NULL
)
```

## Arguments

- bamDir:

  Directory of the BAM file, relative to `workDir`. The file is read
  from `file.path(workDir, bamDir, bamFile)`. `NULL` reads the file from
  `workDir`. This argument is not used when `bamFile` is an absolute
  path

- bamFile:

  File name of the BAM file. A file name is resolved from `workDir` and
  `bamDir`. An absolute path names the file directly, and then `workDir`
  and `bamDir` are not used to find it

- gr:

  `"SeqInfo"` uses every contig in the BAM header. Any other string is
  the file path of a region file. A relative path is resolved from
  `workDir`. An absolute path is used as given

- canChr:

  Drop contigs outside the canonical chromosome set when `TRUE`. Default
  is `TRUE`

- depth:

  Maximum overlapping alignments at one position. Default is `1e6`

- baseq:

  Minimum base quality. Default is 20

- mapq:

  Minimum mapping quality. Default is 20

- coverage:

  Minimum sum of the A, C, G and T nucleotide counts. `NULL` keeps every
  piled position

- genome:

  BSgenome package name, a BSgenome object, or named reference
  sequences. Default is `BSgenome.Hsapiens.UCSC.hg38`

- tmpDir:

  Directory for chunk files. Default is `tempdir`

- postfix:

  Text inserted before the `.csv` extension. `NULL` uses `PileupResults`

- threads:

  Workers for the pileup. Default is 1, which stays in the current
  process. A larger value uses a PSOCK cluster and needs this package to
  be installed

- workDir:

  Directory used to resolve a relative BAM file name and a relative
  region file. `NULL` uses the current directory

## Value

The file path of the written CSV. The value is invisible, so assign it
or pass it to `print` to see the path

## Details

Alignments in `bamFile` are piled up. `gr = "SeqInfo"` uses every contig
in the BAM header. Any other value of `gr` is a tab-separated region
file with columns `seqnames`, `start` and `end`.

A position is kept when it passes the base-quality, mapping-quality and
coverage filters. Each kept position is one row of the table. The
columns are `position`, `reference`, `A`, `C`, `G` and `T`. The last
four columns are nucleotide counts.

The table is written as a CSV file in the same directory as the BAM
file. The function returns that file path. The value is invisible, so
assign the path or pass the call to `print`. Pass the returned path to
`summarisePileup`, `fitSimulation` or `callSites`.

`genome` is the name of a BSgenome package, a BSgenome object, or any
named set of sequences whose names match the BAM contigs. Canonical
chromosomes are 1-22, X, Y, M and MT, with or without a `chr` prefix.
Set `canChr = FALSE` to keep every contig in the header.

## Examples

``` r
bam <- system.file("extdata", "ex1.bam", package = "Rsamtools")
if (nzchar(bam)) {
    workDir <- tempfile("pileup")
    dir.create(workDir)
    file.copy(
        c(bam, paste0(bam, ".bai")),
        file.path(workDir, c("ex1.bam", "ex1.bam.bai"))
    )
    info <- Rsamtools::seqinfo(Rsamtools::BamFile(
        file.path(workDir, "ex1.bam")
    ))
    ref <- Biostrings::DNAStringSet(vapply(
        Seqinfo::seqlengths(info),
        function(n) paste(rep("A", n), collapse = ""),
        character(1)
    ))
    names(ref) <- Seqinfo::seqnames(info)
    collectBasesPileup(
        bamFile = "ex1.bam",
        gr = "SeqInfo",
        canChr = FALSE,
        baseq = 0,
        mapq = 0,
        genome = ref,
        threads = 1,
        postfix = "example",
        workDir = workDir
    )
}
```
