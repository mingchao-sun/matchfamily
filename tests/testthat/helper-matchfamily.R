# Loads the module code when the package is not installed (development use from the module folder) and defines helpers.
library(testthat)
root <- normalizePath(file.path(test_path(), "..", ".."))
if (!exists("mf_estimate")) {
    suppressMessages({library(jmvcore); library(R6); library(ggplot2)})
    r_files <- c(file.path(root, "R", "00jmv.R"), file.path(root, "R", paste0("engine_", c("ps", "weight", "balance", "ebal", "match", "compare", "sens"), ".R")),
                 file.path(root, "R", "common.R"), list.files(file.path(root, "R"), "[.]h[.]R$", full.names = TRUE), list.files(file.path(root, "R"), "[.]b[.]R$", full.names = TRUE))
    for (f in r_files) source(f)
}
# The reference scripts of tests/ compare the engines with other packages and report the number of failed checks; they are run in the module
# folder and the number of failures is the result. The reference packages may live in a library named by MF_REFLIB.
lib <- Sys.getenv("MF_REFLIB"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
run_reference <- function(script) {
    old <- setwd(root); on.exit(setwd(old))
    e <- new.env(parent = globalenv())
    e$quit <- function(...) invisible(NULL)
    out <- capture.output(sys.source(file.path(root, "tests", script), envir = e))
    n <- c(e$fails, e$nfail)
    if (is.null(n)) n <- 0
    if (n > 0) message(paste(out, collapse = "\n"))
    n
}
