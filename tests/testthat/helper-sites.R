toy_sites <- function(n_snp = 20L, n_non = 40L) {
    data.frame(
        position = paste0("chr1:", seq_len(n_snp + n_non)),
        reference = "A",
        A = c(rep(20L, n_snp), rep(40L, n_non)),
        C = c(rep(18L, n_snp), rep(1L, n_non)),
        G = 0L,
        T = 0L,
        stringsAsFactors = FALSE
    )
}

toy_labels <- function(sites, n_snp) {
    data.frame(
        position = sites$position[seq_len(n_snp)],
        stringsAsFactors = FALSE
    )
}
