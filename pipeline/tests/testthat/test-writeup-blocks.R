# Per-block sentence-generation tests, including null-result and block-not-run cases.

wu_source()

new_ctx <- function() writeup_new_ctx(wu_pipeline_dir(), fx_config(), schema_version = 2L)

test_that("preprocessing paragraph reports QC thresholds and variant counts", {
  ctx <- new_ctx(); g <- fx_gwas_full()
  p <- methods_preprocessing(ctx, g, NULL)
  expect_true(grepl("quality-controlled", p))
  expect_true(grepl("0.9", p))      # INFO threshold read from config
  expect_true(grepl("9,000,000", p))
  expect_true(grepl("7,000,000", p))
  expect_true(grepl("GRCh37", p))
  expect_true("preprocessing" %in% ctx$ran_blocks)
})

test_that("LDSC methods + results emitted when the block ran, NULL otherwise", {
  ctx <- new_ctx()
  expect_true(grepl("LD Score Regression", methods_ldsc_h2(ctx, fx_gwas_full(), NULL)))
  expect_true(grepl("0.066", results_ldsc_h2(ctx, fx_gwas_full(), NULL)))
  # cross-ancestry GWAS has no LDSC output -> NULL (not "not performed")
  expect_null(methods_ldsc_h2(ctx, fx_gwas_null(), NULL))
  expect_null(results_ldsc_h2(ctx, fx_gwas_null(), NULL))
})

test_that("liability-scale h2 added (with Lee 2011 cite) only when a prevalence is supplied", {
  ctx <- new_ctx(); g <- fx_gwas_full()
  v <- g$gwas_qc$ldsc_dat$val
  # no prevalence (or NA from Django) -> observed scale only, no citation pulled in
  expect_false(grepl("liability", results_ldsc_h2(ctx, g, list(prevalence = NA, sampling = NA))))
  expect_false("lee2011liability" %in% ctx$bibkeys_used)
  # K without P -> no conversion (no default P)
  expect_false(grepl("liability", results_ldsc_h2(ctx, g, list(prevalence = 0.01, sampling = NA))))
  # K = 0.01, P = 0.5 -> same factor as LDSC --samp-prev 0.5 --pop-prev 0.01
  f <- 0.01^2 * 0.99^2 / (0.25 * dnorm(qnorm(0.99))^2)
  p <- results_ldsc_h2(ctx, g, list(prevalence = 0.01, sampling = 0.5))
  expect_true(grepl("on the liability scale", p))
  expect_true(grepl(fmt_num(v$obs_h2_est * f, ctx$opt), p, fixed = TRUE))
  expect_true(grepl("sample prevalence of 0.5", p))
  expect_true(grepl("@lee2011liability", p, fixed = TRUE))
  # out-of-range K ignored
  expect_false(grepl("liability", results_ldsc_h2(new_ctx(), g, list(prevalence = 1.5, sampling = 0.5))))
})

test_that("a not-run block (COJO requested but absent) yields NULL paragraphs", {
  ctx <- new_ctx(); g <- fx_gwas_full()   # cojo = NULL in fixture
  expect_null(methods_cojo(ctx, g, NULL))
  expect_null(results_cojo(ctx, g, NULL))
  expect_false("cojo" %in% ctx$ran_blocks)
})

test_that("a switched-off block (SumHer) yields NULL paragraphs", {
  ctx <- new_ctx()
  expect_null(methods_sumher(ctx, fx_gwas_full(), NULL))
  expect_null(results_sumher(ctx, fx_gwas_full(), NULL))
})

test_that("TWAS results report test count, FDR count and coloc subset", {
  ctx <- new_ctx()
  r <- results_twas(ctx, fx_gwas_full(), NULL)
  expect_true(grepl("tested 3 associations", r))
  expect_true(grepl("2 were significant", r))
  expect_true(grepl("1 also showed colocalisation", r))
  expect_true(grepl("P.FDR = 1.0e-07", r))
})

test_that("TWAS null-result produces an explicit none-significant sentence", {
  ctx <- new_ctx()
  r <- results_twas(ctx, fx_gwas_null(), NULL)
  expect_true(grepl("none were significant after FDR correction", r))
  expect_false(grepl("strongest association", r))
})

test_that("MAGMA results count FDR-significant genes", {
  ctx <- new_ctx()
  r <- results_magma_gene(ctx, fx_gwas_full(), NULL)
  expect_true(grepl("tested 2 associations", r))
  expect_true(grepl("1 was significant", r))
  expect_true(grepl("GENE1", r))
})

test_that("clump results report locus count and top variant", {
  ctx <- new_ctx()
  r <- results_clump(ctx, fx_gwas_full(), NULL)
  # clumping runs at the suggestive p1 (1e-5); the GW-significant subset is reported separately
  expect_true(grepl("2 independent loci at the suggestive threshold (P < 1.0e-05)", r, fixed = TRUE))
  expect_true(grepl("of which 2 reached genome-wide significance (P < 5.0e-08)", r, fixed = TRUE))
  expect_true(grepl("rs1", r))
  expect_true(grepl("GENEA", r))
})

test_that("present-but-empty SMR block is not described (results NULL)", {
  ctx <- new_ctx()
  expect_null(methods_smr_exp(ctx, fx_gwas_full(), NULL))   # results = NULL
  expect_null(results_smr_exp(ctx, fx_gwas_full(), NULL))
})

test_that("MAGMA reports the registry version and is not flagged unpinned", {
  ctx <- new_ctx()
  m <- methods_magma_gene(ctx, fx_gwas_full(), NULL)
  expect_true(grepl("MAGMA (v1.10)", m, fixed = TRUE))
  expect_false(any(grepl("MAGMA version is not recorded", ctx$warnings)))
})

test_that("an unpinned tool still resolves to the honest 'not pinned upstream' string", {
  pd <- wu_pipeline_dir()
  expect_identical(writeup_resolve_version(list(unpinned = TRUE), pd),
                   "version not pinned upstream")
})
