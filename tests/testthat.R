# Runs the testthat suite of the module (from the module folder):  Rscript tests/testthat.R
# The helper loads the module code from R/ when the package is not installed. Tests that compare with a reference package are skipped
# when that package is missing (reference-only packages can be put in a library named by MF_REFLIB).
library(testthat)
path <- if (dir.exists("tests/testthat")) "tests/testthat" else "testthat"
test_dir(path, stop_on_failure = TRUE)
