# Count A, C, G and T coverage in a BAM file

Count A, C, G and T read coverage at piled positions.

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
  genome = "BSgenome.Hsapiens.UCSC.hg19",
  tmpDir = tempdir(),
  postfix = NULL,
  threads = 1L,
  workDir = NULL,
  file = NULL
)
```

## Arguments

- bamDir:

  Directory of the BAM file, relative to `workDir`. The file is read
  from `file.path(workDir, bamDir, bamFile)`. `NULL` reads the file from
  `workDir`. This argument is not used when `bamFile` is an absolute
  path or a `BamFile`

- bamFile:

  A `BamFile`, or the file name of a BAM file. A file name is resolved
  from `workDir` and `bamDir`. An absolute path names the file directly,
  and then `workDir` and `bamDir` are not used to find it

- gr:

  `"SeqInfo"` uses every contig in the BAM header. A `GRanges` supplies
  the regions directly. Any other string is the file path of a region
  file. A relative path is resolved from `workDir`. An absolute path is
  used as given

- canChr:

  Drop contigs outside the canonical chromosome set when `TRUE`. Default
  value is `TRUE`

- depth:

  Maximum overlapping alignments at one position. Default value is `1e6`

- baseq:

  Minimum base quality. Default value is 20

- mapq:

  Minimum mapping quality. Default value is 20

- coverage:

  Minimum sum of the A, C, G and T nucleotide counts. `NULL` keeps every
  piled position

- genome:

  BSgenome package name, a BSgenome object, or named reference
  sequences. Default value is `BSgenome.Hsapiens.UCSC.hg19`

- tmpDir:

  Directory for chunk files. Default value is `tempdir`

- postfix:

  Text used when writing `<bam>.<postfix>.csv` beside the BAM file.
  `NULL`, the default, does not write that file

- threads:

  Workers for the pileup. Default value is 1, which stays in the current
  process. A larger value uses a PSOCK cluster and needs this package to
  be installed

- workDir:

  Directory used to resolve a relative BAM file name and a relative
  region file. `NULL` uses the current directory

- file:

  Optional CSV path. `NULL`, the default, does not write a file

## Value

A `RangedSummarizedExperiment` with assays `A`, `C`, `G` and `T`

## Details

Alignments in `bamFile` are piled up. `bamFile` may be a file name or a
`BamFile`. `gr = "SeqInfo"` uses every contig in the BAM header. A
`GRanges` is used as the scan regions. Any other value of `gr` is a
tab-separated region file with columns `seqnames`, `start` and `end`.

A position is kept when it passes the base-quality, mapping-quality and
coverage filters. The result is a one-sample site table: one assay for
each of A, C, G and T, and the reference base on the row ranges.

The table is kept in memory. Chunk files are read back in full and bound
into that one table. There is no streaming path, so a chromosome-length
pileup needs memory for every counted row. The vignette uses a
20000-site window. `file` writes that table to a CSV path. A `postfix`
without `file` writes `<bam>.<postfix>.csv` beside the BAM file, which
is the previous location of the count file. `workDir = NULL` uses the
current directory to resolve a relative BAM name or region file.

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
    link <- Rsamtools::BamFile(file.path(workDir, "ex1.bam"))
    info <- Rsamtools::seqinfo(link)
    ref <- Biostrings::DNAStringSet(vapply(
        Seqinfo::seqlengths(info),
        function(n) paste(rep("A", n), collapse = ""),
        character(1)
    ))
    names(ref) <- Seqinfo::seqnames(info)
    regions <- GenomicRanges::GRanges(
        seqnames = Seqinfo::seqnames(info),
        ranges = IRanges::IRanges(1, Seqinfo::seqlengths(info))
    )
    collectBasesPileup(
        bamFile = link,
        gr = regions,
        canChr = FALSE,
        baseq = 0,
        mapq = 0,
        genome = ref,
        threads = 1,
        workDir = workDir
    )
}
#> class: RangedSummarizedExperiment 
#> dim: 3136 1 
#> metadata(0):
#> assays(4): A C G T
#> rownames(3136): seq1:1 seq1:2 ... seq2:1566 seq2:1567
#> rowData names(1): reference
#> colnames(1): ex1
#> colData names(0):
```
