# LD Hub reliability of LDSC genetic correlations (scripts/functions/gencor_reliability.R)

pipeline_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."))
source(file.path(pipeline_dir, "scripts", "functions", "gencor_reliability.R"))

# Minimal LDSC --rg log with the per-trait sections LDSC writes.
fake_log <- function(h2_1 = "0.065 (0.0075)", chi_1 = "1.1347", int_1 = "1.0306 (0.0078)",
                     h2_2 = "0.3242 (0.0446)", chi_2 = "1.3552", int_2 = "1.0007 (0.0111)") {
  c("Heritability of phenotype 1", "---------------------------",
    paste("Total Observed scale h2:", h2_1), "Lambda GC: 1.1", paste("Mean Chi^2:", chi_1),
    paste("Intercept:", int_1), "Ratio: 0.2 (0.05)", "",
    "Heritability of phenotype 2/2", "-----------------------------",
    paste("Total Observed scale h2:", h2_2), "Lambda GC: 1.4", paste("Mean Chi^2:", chi_2),
    paste("Intercept:", int_2), "",
    "Genetic Covariance", "------------------", "Total Observed scale gencov: 0.0194 (0.0108)",
    "Intercept: 0.0805 (0.0058)", "", "Genetic Correlation", "-------------------",
    "Genetic Correlation: 0.1338 (0.0729)")
}

test_that("pipeline and viewer copies are identical", {
  viewer <- file.path(pipeline_dir, "shiny_apps", "output_explorer_embed", "R", "utils_gencor_reliability.R")
  expect_identical(readLines(viewer), readLines(file.path(pipeline_dir, "scripts", "functions", "gencor_reliability.R")))
})

test_that("diagnostics are read per trait, not from the gencov section", {
  d <- gencor_log_diagnostics(fake_log())
  expect_equal(d$h2_z_1, 0.065 / 0.0075)
  expect_equal(d$mean_chi2_2, 1.3552)
  expect_equal(d$intercept_1, 1.0306)
  expect_equal(d$intercept_2, 1.0007)
  expect_equal(d$h2_2, 0.3242)
  expect_equal(d$h2_se_1, 0.0075)
  expect_true(all(is.na(unlist(gencor_log_diagnostics(character(0))))))
})

test_that("classification follows the LD Hub thresholds (intercept not used)", {
  tab <- data.frame(name = c("ok", "lowz", "flat", "midz", "int", "nort"),
                    rg = c(0.1, 0.1, 0.1, 0.1, 0.1, NA))
  logs <- list(ok = fake_log(), lowz = fake_log(h2_2 = "0.01 (0.01)"),
               flat = fake_log(chi_2 = "1.01"), midz = fake_log(h2_2 = "0.03 (0.01)"),
               int = fake_log(int_2 = "1.25 (0.01)"), nort = fake_log())
  r <- gencor_add_reliability(tab, logs)
  expect_equal(r$reliability, c("OK", "Unreliable", "Unreliable", "Caution", "OK", NA))
  expect_match(r$reliability_note[2], "reference GWAS SNP-h", fixed = TRUE)
  expect_equal(r$intercept_2[5], 1.25)  # recorded, but not a criterion
})

test_that("the submitted GWAS's own status uses its median diagnostics", {
  tab <- gencor_add_reliability(data.frame(name = c("a", "b"), rg = c(0.1, 0.2)),
                                list(a = fake_log(h2_1 = "0.01 (0.01)"), b = fake_log(h2_1 = "0.012 (0.01)")))
  pr <- gencor_primary_reliability(tab)
  expect_equal(pr$status, "Unreliable")
  expect_true(all(tab$reliability == "Unreliable"))
})
