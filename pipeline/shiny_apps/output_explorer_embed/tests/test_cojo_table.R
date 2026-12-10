# Data-level tests for the COJO lead-variant table (R/utils_cojo.R) and the
# cross-GWAS COJO locus rows (.gd_long_locus_cojo in R/utils_comparison.R).
# No Shiny / bundle needed. Run from the app directory:
#   Rscript -e "testthat::test_file('tests/test_cojo_table.R')"

library(testthat)
library(data.table)

app_dir <- if (file.exists("R/utils_cojo.R")) "." else ".."
source(file.path(app_dir, "R", "utils_cojo.R"))
source(file.path(app_dir, "R", "utils_data.R"))
source(file.path(app_dir, "R", "utils_comparison.R"))

# As packaged by process_cojo.R: marginal BETA/SE/P plus joint bJ/bJ_se/pJ.
# rs2 is jointly (pJ 1e-9) but not marginally (P 0.3) genome-wide significant.
fx_cojo <- function() data.table(
  CHR = c(1, 1, 2), BP = c(100, 5000000, 300), SNP = c("rs1", "rs2", "rs3"),
  A1 = "A", A2 = "G",
  BETA = c(0.05, 0.002, -0.04), SE = c(0.007, 0.006, 0.006), P = c(1e-10, 0.3, 1e-9),
  bJ = c(0.049, 0.08, -0.039), bJ_se = c(0.007, 0.012, 0.006), pJ = c(2e-10, 1e-9, 3e-8),
  FREQ = 0.3, REF.FREQ = 0.31, N = 1e5,
  NearestGene = c("GENEA", "GENEB (+2kb)", "GENEC"))

test_that("counts are on joint pJ; marginal P < 5e-8 is the flagged subset", {
  x <- cojo_lead_table(fx_cojo())
  expect_equal(x$n_joint, 3)
  expect_equal(x$n_marginal, 2)
  expect_equal(x$n_flagged, 1)
})

test_that("joint-only rows are hidden by default and shown flagged when toggled off", {
  on <- cojo_lead_table(fx_cojo())$table
  expect_equal(on$SNP, c("rs1", "rs3"))
  off <- cojo_lead_table(fx_cojo(), hide_marginal_nonsig = FALSE)$table
  expect_equal(off$SNP, c("rs1", "rs2", "rs3"))
  expect_equal(off$Marginal_GWS[off$SNP == "rs2"], "No")
  expect_equal(off$Marginal_GWS[off$SNP != "rs2"], c("Yes", "Yes"))
})

test_that("table shows marginal and joint columns side by side", {
  cols <- names(cojo_lead_table(fx_cojo())$table)
  expect_true(all(c("BETA", "SE", "P", "bJ", "bJ_se", "pJ", "Marginal_GWS") %in% cols))
  expect_lt(match("P", cols), match("bJ", cols))
  expect_lt(match("bJ_se", cols), match("pJ", cols))
  expect_false("N" %in% cols)
})

test_that("old bundles without bJ/bJ_se still produce a table", {
  old <- fx_cojo()[, !c("bJ", "bJ_se")]
  x <- cojo_lead_table(old)
  expect_false(any(c("bJ", "bJ_se") %in% names(x$table)))
  expect_equal(x$n_joint, 3)
  # pre-pJ bundle: significance falls back to P
  older <- fx_cojo()[P < 5e-8, !c("bJ", "bJ_se", "pJ")]
  y <- cojo_lead_table(older)
  expect_equal(c(y$n_joint, y$n_marginal), c(2, 2))
})

test_that("caption reports both counts and the toggle state", {
  cap <- cojo_caption(cojo_lead_table(fx_cojo()))
  expect_match(cap, "3 conditionally independent signals at joint P < 5e-08")
  expect_match(cap, "2 also genome-wide significant in the marginal GWAS")
  expect_match(cap, "1 flagged .*\\(hidden\\)")
  expect_match(cojo_caption(cojo_lead_table(fx_cojo(), hide_marginal_nonsig = FALSE)),
               "\\(shown, highlighted\\)")
})

test_that("cross-GWAS COJO loci use joint stats for marginally significant signals only", {
  gd_read <- function(gd, gwas, block) list(cojo = fx_cojo())
  environment(.gd_long_locus_cojo) <- environment()
  d <- .gd_long_locus_cojo(NULL, "G1")
  expect_setequal(d$entity_id, c("GENEA", "GENEC"))
  expect_equal(d$statistic[d$entity_id == "GENEA"], 0.049)
  expect_equal(d$se[d$entity_id == "GENEA"], 0.007)
  expect_equal(d$p[d$entity_id == "GENEA"], 2e-10)
})

test_that("pc_only swaps in the protein-coding nearest gene and drops the companion column", {
  d <- fx_cojo(); d$NearestGeneProteinCoding <- c("PCA", "PCB (+9kb)", "None")
  off <- cojo_lead_table(d, hide_marginal_nonsig = FALSE)$table
  on  <- cojo_lead_table(d, hide_marginal_nonsig = FALSE, pc_only = TRUE)$table
  expect_equal(off$NearestGene, c("GENEA", "GENEB (+2kb)", "GENEC"))
  expect_equal(on$NearestGene, c("PCA", "PCB (+9kb)", "None"))
  expect_false("NearestGeneProteinCoding" %in% names(on))
  # Older bundles without the column: option is a no-op.
  expect_equal(cojo_lead_table(fx_cojo(), pc_only = TRUE)$table$NearestGene, c("GENEA", "GENEC"))
})

test_that("older bundles: pc_only derives protein-coding genes from NearestGene", {
  d <- fx_cojo(); d$NearestGene <- c("GENEA, RP11-1 (+3kb), PCX (-20kb)", "MIR1 (+2kb)", "GENEC")
  t <- cojo_lead_table(d, hide_marginal_nonsig = FALSE, pc_only = TRUE,
                       pc_symbols = c("GENEA", "PCX", "GENEC"))$table
  expect_equal(t$NearestGene, c("GENEA, PCX (-20kb)", "None", "GENEC"))
  expect_equal(nearest_gene_pc(c(NA, "None", "X (+1kb)"), "X"), c("None", "None", "X (+1kb)"))
})
