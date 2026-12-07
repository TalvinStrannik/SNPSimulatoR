#' @title Rebuild the chromosome 22 example
#' @description Download the public 10x Genomics NA12878 phased BAM, the
#'   HG001 GRCh37 v4.2.1 benchmark and chromosome 22 of hg19 with
#'   BiocFileCache, count the vignette window and fit the bundled callers.
#'   Pass a local BAM path to reuse a copy that is already on disk.
#'
#' Run from the package root:
#'   Rscript inst/scripts/make-chr22-example.R
#'   Rscript inst/scripts/make-chr22-example.R D:/path/to/NA12878_phased_possorted_bam.bam
#'
#' The cache is SNPSIM_CACHE, or SNPSimulatoR-cache in the working directory
#' A local BAM uses SNPSimulatoR-cache next to that file when SNPSIM_CACHE
#' is unset
#'
#' The BAM is the 10x Genomics NA12878 phased alignment on GRCh37:
#' https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA12878/10XGenomics/NA12878_phased_possorted_bam.bam

bamUrl <- paste0(
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/",
    "data/NA12878/10XGenomics/NA12878_phased_possorted_bam.bam"
)
baiUrl <- paste0(bamUrl, ".bai")
vcfUrl <- paste0(
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/",
    "release/NA12878_HG001/latest/GRCh37/",
    "HG001_GRCh37_1_22_v4.2.1_benchmark.vcf.gz"
)
bedUrl <- paste0(
    "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/",
    "release/NA12878_HG001/latest/GRCh37/",
    "HG001_GRCh37_1_22_v4.2.1_benchmark.bed"
)
fastaUrl <- paste0(
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/",
    "chromosomes/chr22.fa.gz"
)

# Same start as the shipped window. HG001 v4.2.1 places only a few
# benchmark SNVs here, so the SNP histograms use the extra sample
windowStart <- 20454899L
windowTarget <- 20000L
extraTarget <- 4000L
baseq <- 20
mapq <- 20
seed <- 1L

# Return the cached copy of a public file, downloading it when needed
cached_file <- function(bfc, url) {
    path <- BiocFileCache::bfcrpath(bfc, url)
    message("Cached ", url)
    path
}

# Put an index beside the file a reader expects
place_beside <- function(source, dest) {
    if (file.exists(dest)) {
        return(invisible(dest))
    }
    linked <- suppressWarnings(file.link(source, dest))
    if (!isTRUE(linked)) {
        linked <- suppressWarnings(file.symlink(source, dest))
    }
    if (!isTRUE(linked) || !file.exists(dest)) {
        copied <- file.copy(source, dest)
        if (!isTRUE(copied)) {
            stop("Could not place ", dest)
        }
    }
    invisible(dest)
}

totals_of <- function(sites) {
    assays <- SummarizedExperiment::assays(sites)
    as.integer(assays$A[, 1L] + assays$C[, 1L] + assays$G[, 1L] + assays$T[, 1L])
}

alt_of <- function(sites) {
    reference <- as.character(SummarizedExperiment::rowData(sites)$reference)
    refCount <- SummarizedExperiment::assay(sites, "A")[, 1L]
    refCount[reference == "C"] <- SummarizedExperiment::assay(sites, "C")[, 1L][reference == "C"]
    refCount[reference == "G"] <- SummarizedExperiment::assay(sites, "G")[, 1L][reference == "G"]
    refCount[reference == "T"] <- SummarizedExperiment::assay(sites, "T")[, 1L][reference == "T"]
    totals_of(sites) - refCount
}

count_ranges <- function(bam, ranges, genome) {
    counted <- collectBasesPileup(
        bamFile = bam,
        gr = ranges,
        canChr = TRUE,
        baseq = baseq,
        mapq = mapq,
        coverage = NULL,
        genome = genome,
        threads = 1L
    )
    colnames(counted) <- "NA12878"
    order <- order(GenomicRanges::start(SummarizedExperiment::rowRanges(counted)))
    counted[order]
}

if (requireNamespace("pkgload", quietly = TRUE) &&
    file.exists("DESCRIPTION")) {
    pkgload::load_all(".", quiet = TRUE)
} else {
    library(SNPSimulatoR)
}

args <- commandArgs(trailingOnly = TRUE)
localBam <- if (length(args) >= 1L && nzchar(args[[1L]])) args[[1L]] else ""
cache <- Sys.getenv("SNPSIM_CACHE", unset = "")
if (nzchar(localBam)) {
    bam <- normalizePath(localBam, winslash = "/", mustWork = TRUE)
    if (!file.exists(paste0(bam, ".bai"))) {
        stop("The BAM index is not beside the BAM: ", paste0(bam, ".bai"))
    }
    message(
        "Using a local copy of ", bamUrl,
        " (", round(file.info(bam)$size / 1e9, 1), " GB)"
    )
    if (!nzchar(cache)) {
        cache <- file.path(dirname(bam), "SNPSimulatoR-cache")
    }
} else if (!nzchar(cache)) {
    cache <- "SNPSimulatoR-cache"
}
bfc <- BiocFileCache::BiocFileCache(cache, ask = FALSE)
if (!nzchar(localBam)) {
    bam <- cached_file(bfc, bamUrl)
    place_beside(cached_file(bfc, baiUrl), paste0(bam, ".bai"))
    message(
        "BAM from the FTP server: ", bamUrl,
        " (", round(file.info(bam)$size / 1e9, 1), " GB)"
    )
}
vcfPath <- cached_file(bfc, vcfUrl)
place_beside(cached_file(bfc, paste0(vcfUrl, ".tbi")), paste0(vcfPath, ".tbi"))
bedPath <- cached_file(bfc, bedUrl)
fastaPath <- cached_file(bfc, fastaUrl)

reference <- Biostrings::readDNAStringSet(fastaPath)
names(reference) <- sub(" .*", "", names(reference))
if (!"chr22" %in% names(reference)) {
    stop("The hg19 chr22 sequence was not named chr22")
}

message("Counting a window that starts at chr22:", windowStart)
end <- windowStart + 200000L
repeat {
    region <- GenomicRanges::GRanges(
        "chr22", IRanges::IRanges(windowStart, end)
    )
    counted <- count_ranges(bam, region, reference)
    deep <- totals_of(counted) >= 10L
    message(
        "Region chr22:", windowStart, "-", end,
        " has ", sum(deep), " sites at coverage >= 10",
        " out of ", nrow(counted), " piled sites"
    )
    if (sum(deep) >= windowTarget || end > 51304566L) {
        break
    }
    end <- end + 100000L
}
chr22Pileup <- counted[deep]
if (nrow(chr22Pileup) < windowTarget) {
    stop("The window has fewer than ", windowTarget, " sites at coverage >= 10")
}
chr22Pileup <- chr22Pileup[seq_len(windowTarget)]
colnames(chr22Pileup) <- "NA12878"
windowRanges <- SummarizedExperiment::rowRanges(chr22Pileup)
message(
    "Window chr22:", min(GenomicRanges::start(windowRanges)), "-",
    max(GenomicRanges::start(windowRanges)),
    " (", nrow(chr22Pileup), " sites)"
)

header <- VariantAnnotation::scanVcfHeader(vcfPath)
contigs <- VariantAnnotation::seqlevels(header)
chrName <- if ("chr22" %in% contigs) "chr22" else "22"
vcf <- VariantAnnotation::readVcf(
    vcfPath,
    genome = "hg19",
    param = VariantAnnotation::ScanVcfParam(
        which = GenomicRanges::GRanges(chrName, IRanges::IRanges(1L, 51304566L)),
        fixed = c("ALT", "FILTER")
    )
)
ref <- as.character(VariantAnnotation::ref(vcf))
alt <- VariantAnnotation::alt(vcf)
altWidth <- lengths(alt)
altBase <- character(length(alt))
one <- altWidth == 1L
altBase[one] <- as.character(unlist(alt[one]))
filt <- VariantAnnotation::filt(vcf)
pass <- if (is.list(filt) || methods::is(filt, "List")) {
    vapply(filt, function(x) any(as.character(x) == "PASS"), logical(1))
} else {
    as.character(filt) == "PASS"
}
snv <- !is.na(ref) & nchar(ref) == 1L & one & nchar(altBase) == 1L & pass
snps <- GenomicRanges::GRanges(
    "chr22",
    IRanges::IRanges(GenomicRanges::start(vcf)[snv], width = 1L)
)
snps <- unique(snps)
message("HG001 benchmark SNVs on chr22: ", length(snps))

windowPos <- GenomicRanges::start(windowRanges)
chr22Snps <- snps[GenomicRanges::start(snps) %in% windowPos]
message("SNP labels inside the window: ", length(chr22Snps))

bed <- utils::read.delim(
    bedPath, header = FALSE, comment.char = "#", stringsAsFactors = FALSE
)
bed <- bed[sub("^chr", "", bed[[1L]]) == "22", , drop = FALSE]
highconf <- GenomicRanges::GRanges(
    "chr22",
    IRanges::IRanges(bed[[2L]] + 1L, bed[[3L]])
)

outside <- snps[!GenomicRanges::start(snps) %in% windowPos]
set.seed(seed)
candidateN <- min(length(outside), extraTarget * 2L)
candidates <- outside[sample.int(length(outside), candidateN)]
candidates <- candidates[order(GenomicRanges::start(candidates))]
message("Counting ", length(candidates), " candidate SNP sites outside the window")
extra <- count_ranges(bam, candidates, reference)
extra <- extra[alt_of(extra) > 0L]
extra <- extra[order(GenomicRanges::start(SummarizedExperiment::rowRanges(extra)))]
if (nrow(extra) < extraTarget) {
    stop("Only ", nrow(extra), " extra SNP sites have a non-reference read")
}
# Spread the sample along the chromosome instead of taking the first rows
pick <- unique(as.integer(ceiling(
    seq(1, nrow(extra), length.out = extraTarget)
)))
if (length(pick) < extraTarget) {
    pick <- seq_len(extraTarget)
}
chr22SnpSample <- extra[pick]
colnames(chr22SnpSample) <- "NA12878"
message("Extra SNP sample: ", nrow(chr22SnpSample), " sites")

supported <- GenomicRanges::start(chr22Snps) %in% windowPos[alt_of(chr22Pileup) > 0L]
snpRows <- c(
    which(windowPos %in% GenomicRanges::start(chr22Snps)[supported]),
    seq_len(nrow(chr22SnpSample)) + nrow(chr22Pileup)
)
combined <- BiocGenerics::rbind(chr22Pileup, chr22SnpSample)
positive <- combined[snpRows]
positive <- positive[totals_of(positive) >= 10L]
# This window overlaps the v4.2.1 high-confidence regions in only about
# 16 kb, fewer confident non-SNP sites than the SNP class
# The non-SNP class is drawn from those regions on the rest of chr22
set.seed(seed)
widths <- as.numeric(GenomicRanges::width(highconf))
draw <- nrow(positive) * 3L
interval <- sample.int(length(highconf), draw, replace = TRUE, prob = widths)
offset <- floor(stats::runif(draw) * widths[interval])
negPos <- unique(GenomicRanges::start(highconf)[interval] + offset)
negPos <- negPos[!negPos %in% GenomicRanges::start(snps)]
negPos <- sort(negPos)
if (length(negPos) < nrow(positive)) {
    stop("Only ", length(negPos), " high-confidence non-SNP positions were drawn")
}
message("Counting ", length(negPos), " candidate non-SNP sites")
negative <- count_ranges(
    bam,
    GenomicRanges::GRanges("chr22", IRanges::IRanges(negPos, width = 1L)),
    reference
)
negative <- negative[totals_of(negative) >= 10L]
negative <- negative[order(
    GenomicRanges::start(SummarizedExperiment::rowRanges(negative))
)]
if (nrow(negative) < nrow(positive)) {
    stop(
        "Only ", nrow(negative),
        " confident non-SNP sites have coverage >= 10"
    )
}
pickNeg <- unique(as.integer(ceiling(
    seq(1, nrow(negative), length.out = nrow(positive))
)))
if (length(pickNeg) < nrow(positive)) {
    pickNeg <- seq_len(nrow(positive))
}
negative <- negative[pickNeg]
trainSites <- BiocGenerics::rbind(positive, negative)
trainLabels <- SummarizedExperiment::rowRanges(positive)
message(
    "Training on ", nrow(positive), " SNP sites and ",
    nrow(negative), " non-SNP sites"
)
trained <- trainCallers(
    trainSites, trainLabels,
    tune = TRUE, folds = 5L, seed = seed, verbose = TRUE
)
metrics <- evaluateCallers(trained)
print(metrics)
chr22Callers <- trained$models
utils::write.table(
    metrics,
    file.path(cache, "caller-metrics.tsv"),
    sep = "\t", row.names = FALSE, quote = FALSE
)

save(chr22Pileup, file = "data/chr22Pileup.rda", compress = "xz")
save(chr22Snps, file = "data/chr22Snps.rda", compress = "xz")
save(chr22SnpSample, file = "data/chr22SnpSample.rda", compress = "xz")
save(chr22Callers, file = "data/chr22Callers.rda", compress = "xz")
message("Saved data/chr22Pileup.rda, chr22Snps.rda, chr22SnpSample.rda and chr22Callers.rda")
