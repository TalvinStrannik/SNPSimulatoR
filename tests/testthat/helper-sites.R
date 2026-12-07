toy_sites <- function(n_snp = 20L, n_non = 40L) {
    asSiteTable(data.frame(
        position = paste0("chr1:", seq_len(n_snp + n_non)),
        reference = "A",
        A = c(rep(20L, n_snp), rep(40L, n_non)),
        C = c(rep(18L, n_snp), rep(1L, n_non)),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    ))
}

toy_labels <- function(sites, n_snp) {
    if (!inherits(sites, "SummarizedExperiment")) {
        sites <- asSiteTable(sites)
    }
    SummarizedExperiment::rowRanges(sites)[seq_len(n_snp)]
}

site_counts <- function(sites) {
    cbind(
        A = site_base(sites, "A"),
        C = site_base(sites, "C"),
        G = site_base(sites, "G"),
        T = site_base(sites, "T")
    )
}

site_base <- function(sites, base) {
    SummarizedExperiment::assay(sites, base)[, 1L]
}

site_meta <- function(sites, column) {
    SummarizedExperiment::rowData(sites)[[column]]
}
