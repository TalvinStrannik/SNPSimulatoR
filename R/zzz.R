.onLoad <- function(libname, pkgname) {
    RcppParallel::setThreadOptions(numThreads = "auto")
    invisible(NULL)
}
