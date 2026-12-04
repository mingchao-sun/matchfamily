# Engines against reference packages (skipped when a reference package is not installed).
test_that("balance statistics and entropy balancing agree with cobalt and WeightIt", {
    skip_if_not_installed("cobalt"); skip_if_not_installed("WeightIt")
    expect_equal(run_reference("reference_m2.R"), 0)
})
test_that("nearest-neighbour matching agrees with Matching", {
    skip_if_not_installed("Matching")
    expect_equal(run_reference("reference_m3.R"), 0)
})
test_that("E-value and Rosenbaum bounds agree with EValue and rbounds", {
    skip_if_not_installed("EValue"); skip_if_not_installed("rbounds")
    expect_equal(run_reference("reference_m4.R"), 0)
})
test_that("overlap weights and CBPS agree with PSweight and CBPS", {
    skip_if_not_installed("PSweight"); skip_if_not_installed("CBPS")
    expect_equal(run_reference("reference_m5.R"), 0)
})
