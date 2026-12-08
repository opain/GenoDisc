#!/usr/bin/Rscript

# Results-paragraph builders — strictly descriptive. Each takes (ctx, g, meta) and
# returns a Markdown paragraph for a block that RAN (with explicit null-result
# sentences), or NULL for a block that did not run. "Number significant" is always
# the per-block FDR count (stored P.FDR < alpha), matching the pipeline tables and
# the Output Viewer. No interpretation, causal or novelty language.

library(glue)

ALPHA <- function(ctx) param(ctx, "fdr_alpha") %||% 0.05

# first existing column among `names`, else NULL
.col <- function(df, names) {
  for (n in names) if (!is.null(df) && n %in% names(df)) return(df[[n]])
  NULL
}

# top-N rows of df ordered by `order_col` (ascending P by default)
.top <- function(df, order_col, n = 3L, decreasing = FALSE) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0 || !order_col %in% names(df)) return(df[0, , drop = FALSE])
  v <- suppressWarnings(as.numeric(df[[order_col]]))
  ord <- order(v, decreasing = decreasing, na.last = NA)
  df[head(ord, n), , drop = FALSE]
}

# stable table reference string
.tref <- function(label, block_id, tab) {
  gstr("(Table W-{label}; see the {tab} of the Output Viewer, packaged block `{block_id}`)")
}

# ---- heritability -----------------------------------------------------------

# Liability-scale clause (Lee et al. 2011) when the submission supplied a population
# prevalence K AND sample prevalence P for this GWAS (gwas_list `prevalence` /
# `sampling`); no default P, since 0.5 is only right for effective-N sumstats. Same
# factor as the viewer's liability_factor() and LDSC's --samp-prev/--pop-prev.
.liab_clause <- function(ctx, meta, est, se, se_lab = "SE") {
  num <- function(x) { x <- suppressWarnings(as.numeric(x %||% NA)); if (length(x) == 0) NA_real_ else x[1] }
  K <- num(meta$prevalence); P <- num(meta$sampling)
  est <- num(est); se <- num(se)
  if (is.na(K) || K <= 0 || K >= 1 || is.na(P) || P <= 0 || P >= 1 || is.na(est)) return("")
  f <- K^2 * (1 - K)^2 / (P * (1 - P) * stats::dnorm(stats::qnorm(1 - K))^2)
  opt <- ctx$opt
  cite <- writeup_ref(ctx, "liability_h2")$cite
  gstr("; {fmt_num(est * f, opt)} ({se_lab} {fmt_num(se * f, opt)}) on the liability scale, ",
       "assuming a population prevalence of {fmt_num(K, opt)} and a sample prevalence of ",
       "{fmt_num(P, opt)} {cite}")
}

results_ldsc_h2 <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "ldsc_dat", "val"); if (is.null(v)) return(NULL)
  opt <- ctx$opt
  gstr(
    "LD-score regression estimated the observed-scale SNP-based heritability at ",
    "{fmt_num(v$obs_h2_est, opt)} (SE {fmt_num(v$obs_h2_se, opt)})",
    "{.liab_clause(ctx, meta, v$obs_h2_est, v$obs_h2_se)}, with an LD-score ",
    "regression intercept of {fmt_num(v$int_est, opt)} (SE {fmt_num(v$int_se, opt)}) ",
    "{.tref('ldsc-h2', 'gwas_qc', 'Heritability tab')}."
  )}

results_sbayesrc <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "sbayesrc_dat", "val"); if (is.null(v)) return(NULL)
  opt <- ctx$opt
  gstr(
    "SBayesRC estimated the SNP-based heritability at {fmt_num(v$h2_mode, opt)} ",
    "(95% HPD {fmt_ci(v$h2_hpd_low, v$h2_hpd_high, opt)})",
    "{.liab_clause(ctx, meta, v$h2_mode, v$h2_sd, 'SD')}, with {fmt_int(v$n_nonzero)} of ",
    "{fmt_int(v$n_snp_total)} variants estimated to have non-zero effect ",
    "{.tref('sbayesrc', 'gwas_qc', 'Heritability tab')}."
  )}

results_sumher <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "sumher_dat", "val"); if (is.null(v)) return(NULL)
  opt <- ctx$opt
  warn <- if (isTRUE(v$missing_warning)) gstr(" (note: {fmt_pct(v$prop_missing, opt)} of reference tagging predictors were absent after QC)") else ""
  gstr(
    "SumHer estimated the SNP-based heritability at {fmt_num(v$h2, opt)} ",
    "(SE {fmt_num(v$h2_sd, opt)}) under the {v$model} model{warn}",
    "{.liab_clause(ctx, meta, v$h2, v$h2_sd)} ",
    "{.tref('sumher', 'gwas_qc', 'Heritability tab')}."
  )}

results_gencor <- function(ctx, g, meta) {
  sec    <- pluck(g, "gwas_qc", "ldsc_gencor_dat", "table")
  within <- pluck(g, "gwas_qc", "ldsc_gencor_within_dat", "table")
  tab <- if (!is.null(sec)) sec else within
  if (is.null(tab)) return(NULL)
  opt <- ctx$opt; n <- nrow(tab)
  nsig <- count_below(tab, "rg_p_fdr", ALPHA(ctx))
  if (n == 0) return(gstr("No genetic correlations were estimated {.tref('gencor', 'gwas_qc', 'Genetic correlation tab')}."))
  top <- .top(tab, "rg_p_fdr", 1L)
  top_clause <- if (nrow(top) == 1) {
    lab <- .col(top, c("label", "name"))
    gstr(" The strongest correlation was with {lab[1]} (rg = {fmt_num(top$rg[1], opt)}, SE {fmt_num(top$rg_se[1], opt)}, P.FDR = {fmt_p(top$rg_p_fdr[1], opt)}).")
  } else ""
  null_clause <- if (nsig == 0) " No genetic correlation was significant after FDR correction." else ""
  gstr(
    "Genetic correlation was tested for {fmt_int(n)} trait {pluralise('pair', n)}; ",
    "{fmt_int(nsig)} {was_were(nsig)} significant after FDR correction (P.FDR < {fmt_num(ALPHA(ctx), opt)}).",
    "{top_clause}{null_clause}{.gencor_reliability_text(ctx, tab)} {.tref('gencor', 'gwas_qc', 'Genetic correlation tab')}"
  )}

# LD Hub reliability caveats (columns from gencor_reliability.R; absent from bundles
# packaged before they existed, in which case nothing is added).
.gencor_reliability_text <- function(ctx, tab) {
  if (!all(c("reliability", "reliability_note", "h2_z_1") %in% names(tab))) return("")
  opt <- ctx$opt; cite <- writeup_ref(ctx, "ldhub")$cite
  rel <- as.character(tab$reliability); rel[is.na(rel) | !nzchar(rel)] <- "OK"
  out <- character(0)
  pr <- gencor_primary_reliability(tab)
  if (!is.null(pr) && pr$status != "OK") {
    out <- c(out, gstr(
      " The submitted GWAS had an LDSC SNP-heritability Z-score of {fmt_num(pr$h2_z, opt)} ",
      "(mean \u03c7\u00b2 {sprintf('%.3f', pr$mean_chi2)}), ",
      if (pr$status == "Unreliable")
        "below the minimum recommended by LD Hub {cite} for interpretable genetic correlations, so these estimates are unreliable."
      else "short of the levels recommended by LD Hub {cite}, so all estimates should be interpreted with caution."))
  }
  # Significant estimates whose partner GWAS fails a criterion (reasons for the
  # submitted GWAS itself are covered above).
  partner <- function(note) {
    r <- trimws(strsplit(note %||% "", ";", fixed = TRUE)[[1]])
    r <- r[nzchar(r) & !startsWith(r, "this GWAS")]
    r <- sub("^(reference|other) GWAS ", "", r)
    # "SNP-h² Z = 3.7 (< 4)" -> "SNP-h² Z = 3.7, below 4" (no nested parentheses)
    r <- sub(" \\(< ([^)]*)\\)$", ", below \\1", r)
    sub(" \\(\u2264 ([^)]*)\\)$", ", at most \\1", r)
  }
  sig <- which(!is.na(tab$rg_p_fdr) & tab$rg_p_fdr < ALPHA(ctx) & rel != "OK")
  lab <- .col(tab, c("label", "name"))
  items <- character(0)
  for (i in sig) {
    r <- partner(as.character(tab$reliability_note[i]))
    if (length(r)) items <- c(items, gstr("{lab[i]} ({paste(r, collapse = '; ')})"))
  }
  # Moot when the submitted GWAS is itself unreliable (every estimate is).
  if (length(items) && (is.null(pr) || pr$status != "Unreliable")) {
    out <- c(out, gstr(" Among the significant correlations, the estimate{if (length(items) > 1) 's' else ''} with ",
                       "{oxford(items)} involved {if (length(items) > 1) 'GWAS' else 'a GWAS'} that did not fully meet these criteria and ",
                       "should be interpreted with caution."))
  }
  # Counts only add information when the submitted GWAS itself passes (otherwise
  # every estimate inherits its status, stated above).
  nu <- sum(rel == "Unreliable"); nc <- sum(rel == "Caution")
  if (nu + nc > 0 && (is.null(pr) || pr$status == "OK")) {
    out <- c(out, gstr(" Under the LD Hub criteria {cite}, {fmt_int(nu)} of the {fmt_int(nrow(tab))} estimates ",
                       "{if (nu == 1) 'was' else 'were'} classed as unreliable and {fmt_int(nc)} as requiring caution."))
  }
  paste(out, collapse = "")
}

# ---- SNP associations -------------------------------------------------------

results_clump <- function(ctx, g, meta) {
  d <- pluck(g, "snp_assoc", "clump"); if (is.null(d)) return(NULL)
  n <- nrow(d); opt <- ctx$opt
  # Clumping runs at the suggestive index threshold (clump$p1 = 1e-5), so `n` is the
  # suggestive count; report the genome-wide significant subset (P < gw_sig_p) separately.
  sugg_p <- param(ctx, "clump", "p1"); gw_p <- param(ctx, "gw_sig_p")
  if (n == 0) return(gstr("No independent loci were identified at the suggestive threshold (P < {fmt_p(sugg_p, opt)}) {.tref('clump', 'snp_assoc', 'SNP associations tab')}."))
  n_gw <- sum(suppressWarnings(as.numeric(d$P)) < gw_p, na.rm = TRUE)
  top <- .top(d, "P", 1L)
  gene <- .col(top, c("NearestGene")); snp <- .col(top, c("SNP", "rsid"))
  lead <- if (!is.null(snp)) snp[1] else if (!is.null(gene)) gene[1] else "the lead variant"
  gw_clause <- if (n_gw > 0)
    gstr(", of which {fmt_int(n_gw)} reached genome-wide significance (P < {fmt_p(gw_p, opt)})")
  else
    gstr("; none reached genome-wide significance (P < {fmt_p(gw_p, opt)})")
  gstr(
    "Clumping identified {fmt_int(n)} independent {pluralise('locus', n, 'loci')} at the ",
    "suggestive threshold (P < {fmt_p(sugg_p, opt)}){gw_clause}. The most significant was {lead}",
    "{if (!is.null(gene)) paste0(' (nearest gene ', gene[1], ')') else ''} ",
    "(P = {fmt_p(top$P[1], opt)}) {.tref('clump', 'snp_assoc', 'SNP associations tab')}."
  )}

results_cojo <- function(ctx, g, meta) {
  d <- pluck(g, "snp_assoc", "cojo"); if (is.null(d)) return(NULL)
  n <- nrow(d); opt <- ctx$opt
  st <- pluck(g, "snp_assoc", "cojo_status")
  fail_clause <- if (!is.null(st) && isTRUE(st$any_failed)) gstr(" ({fmt_int(st$n_failed)} chromosome(s) were skipped because the number of signals exceeded the LD reference size.)") else ""
  if (n == 0) return(gstr("No conditionally independent signals were identified by COJO{fail_clause} {.tref('cojo', 'snp_assoc', 'SNP associations tab')}."))
  # Every row is a joint signal (pJ < 5e-8; COJO's selection threshold). Where pJ is
  # present, P is the MARGINAL GWAS p-value: report how many signals are also
  # marginally genome-wide significant, and take the strongest signal from those
  # (the set the viewer shows by default), since joint-only signals are often
  # LD-reference artefacts. Pre-pJ bundles: single count, as before.
  pj <- if ("pJ" %in% names(d)) "pJ" else "P"
  gws <- 5e-8
  marg <- if (pj == "pJ") suppressWarnings(as.numeric(d$P)) < gws else rep(TRUE, n)
  marg[is.na(marg)] <- FALSE
  n_marg <- sum(marg)
  top <- .top(if (n_marg > 0) d[marg, , drop = FALSE] else d, pj, 1L)
  gene <- .col(top, c("NearestGene")); snp <- .col(top, c("SNP"))
  n_joint_only <- n - n_marg
  rest_clause <- if (n_joint_only > 0) gstr(
    "; the remaining {fmt_int(n_joint_only)} {if (n_joint_only == 1) 'is' else 'are'} significant ",
    "only jointly and may reflect LD differences between the GWAS and the LD reference panel"
  ) else ""
  count_clause <- if (pj == "pJ") gstr(
    " at joint P < {fmt_p(gws, opt)}, of which {fmt_int(n_marg)} ",
    "{if (n_marg == 1) 'was' else 'were'} also genome-wide significant in the marginal GWAS ",
    "(P < {fmt_p(gws, opt)}){rest_clause}"
  ) else ""
  strongest <- if (pj == "pJ" && n_marg > 0) "The strongest of the marginally significant signals" else "The strongest joint signal"
  gstr(
    "COJO identified {fmt_int(n)} conditionally independent association ",
    "{pluralise('signal', n)}{count_clause}. {strongest} was {if (!is.null(snp)) snp[1] else 'the top variant'}",
    "{if (!is.null(gene)) paste0(' (nearest gene ', gene[1], ')') else ''} ",
    "(joint P = {fmt_p(top[[pj]][1], opt)}){fail_clause} {.tref('cojo', 'snp_assoc', 'SNP associations tab')}."
  )}

results_finemap <- function(ctx, g, meta) {
  d <- pluck(g, "snp_assoc", "susie", "L1"); if (is.null(d)) return(NULL)
  opt <- ctx$opt
  # a real credible set has a non-NA cs (the no-signal case is a single all-NA row)
  cs <- .col(d, c("cs"))
  has_cs <- if (!is.null(cs)) !is.na(cs) else rep(FALSE, nrow(d))
  n <- sum(has_cs)
  if (n == 0) return(gstr("No 95% credible sets were resolved by fine-mapping {.tref('finemap', 'snp_assoc', 'SNP associations tab')}."))
  dd <- d[has_cs, , drop = FALSE]
  top <- .top(dd, "TopPIP", 1L, decreasing = TRUE)
  gene <- .col(top, c("Gene"))
  gstr(
    "Fine-mapping resolved {fmt_int(n)} credible {pluralise('set', n)} at the 95% level. ",
    "The credible set with the highest posterior inclusion probability ",
    "(TopPIP = {fmt_num(top$TopPIP[1], opt)}) mapped to {if (!is.null(gene)) gene[1] else 'an unannotated region'} ",
    "{.tref('finemap', 'snp_assoc', 'SNP associations tab')}."
  )}

# ---- molecular associations -------------------------------------------------

# shared descriptive sentence for a FDR + (optional) support column molecular block
.mol_result <- function(ctx, df, fdr_col, p_col, label_col, block_id, tab, analysis,
                        support_col = NULL, support_desc = NULL, support_rule = NULL) {
  opt <- ctx$opt; n <- nrow(df)
  if (n == 0) return(gstr("No {analysis} associations were tested {.tref(block_id, block_id, tab)}."))
  nsig <- count_below(df, fdr_col, ALPHA(ctx))
  support_clause <- ""
  if (!is.null(support_col) && support_col %in% names(df) && nsig > 0) {
    sig <- df[suppressWarnings(as.numeric(df[[fdr_col]])) < ALPHA(ctx) & !is.na(df[[fdr_col]]), , drop = FALSE]
    nsupp <- if (is.null(support_rule)) count_below(sig, support_col, ALPHA(ctx)) else sum(support_rule(suppressWarnings(as.numeric(sig[[support_col]]))), na.rm = TRUE)
    support_clause <- gstr(", of which {fmt_int(nsupp)} also {support_desc}")
  }
  if (nsig == 0) {
    return(gstr(
      "{analysis} tested {fmt_int(n)} associations; none were significant after FDR ",
      "correction (P.FDR < {fmt_num(ALPHA(ctx), opt)}) {.tref(block_id, block_id, tab)}."
    ))
  }
  top <- .top(df, p_col, 1L)
  lab <- .col(top, label_col)
  panel <- .col(top, c("PANEL", "Panel"))
  panel_clause <- if (!is.null(panel)) gstr(" in {panel[1]}") else ""
  gstr(
    "{analysis} tested {fmt_int(n)} associations; {fmt_int(nsig)} {was_were(nsig)} significant ",
    "after FDR correction (P.FDR < {fmt_num(ALPHA(ctx), opt)}){support_clause}. The strongest ",
    "association was {if (!is.null(lab)) lab[1] else 'the top feature'}{panel_clause} ",
    "(P = {fmt_p(top[[p_col]][1], opt)}, P.FDR = {fmt_p(top[[fdr_col]][1], opt)}) ",
    "{.tref(block_id, block_id, tab)}."
  )}

results_twas <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "exp", "fusion", "res"); if (is.null(d)) return(NULL)
  .mol_result(ctx, d, "TWAS.P.FDR", "TWAS.P", c("Gene Symbol", "Ensembl ID"),
              "mol_assoc/exp/fusion", "TWAS tab", "Transcriptome-wide association analysis",
              support_col = "COLOC_logical", support_desc = "showed colocalisation support",
              support_rule = function(v) v == 1 | v == TRUE)
}

results_pwas <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "protein", "fusion", "results"); if (is.null(d)) return(NULL)
  .mol_result(ctx, d, "pwas_all.P.FDR", "pwas_all.P", c("Gene Symbol", "Ensembl ID"),
              "mol_assoc/protein/fusion", "PWAS tab", "Proteome-wide association analysis",
              support_col = "COLOC_logical", support_desc = "showed colocalisation support",
              support_rule = function(v) v == 1 | v == TRUE)
}

results_smr_exp <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "exp", "smr", "results"); if (is.null(d)) return(NULL)
  .mol_result(ctx, d, "p_SMR.FDR", "p_SMR", c("Gene Symbol", "Ensembl ID"),
              "mol_assoc/exp/smr", "SMR tab", "SMR of gene expression",
              support_col = "p_HEIDI", support_desc = "passed the HEIDI test (p_HEIDI > 0.05)",
              support_rule = function(v) v > 0.05)
}

results_smr_protein <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "protein", "smr", "results"); if (is.null(d)) return(NULL)
  .mol_result(ctx, d, "p_SMR.FDR", "p_SMR", c("Gene Symbol", "Ensembl ID"),
              "mol_assoc/protein/smr", "SMR tab", "SMR of protein levels",
              support_col = "p_HEIDI", support_desc = "passed the HEIDI test (p_HEIDI > 0.05)",
              support_rule = function(v) v > 0.05)
}

results_magma_gene <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "magma"); if (is.null(d)) return(NULL)
  .mol_result(ctx, d, "P.FDR", "P", c("ID"),
              "mol_assoc/magma", "MAGMA tab", "MAGMA gene-level analysis")
}

# ---- effector-gene prioritisation -------------------------------------------

results_coding <- function(ctx, g, meta) {
  d <- pluck(g, "credset_coding", "summary"); if (is.null(d)) return(NULL)
  d <- as.data.frame(d); opt <- ctx$opt
  n <- nrow(d)
  if (n == 0) return(gstr("No credible sets were available for coding annotation {.tref('coding', 'credset_coding', 'Effector-genes tab')}."))
  frac <- suppressWarnings(as.numeric(.col(d, c("frac_protein_altering"))))
  nflag <- sum(frac >= 0.5, na.rm = TRUE)
  top <- .top(d, "frac_protein_altering", 1L, decreasing = TRUE)
  tg <- .col(top, c("top_coding_gene"))
  tf <- suppressWarnings(as.numeric(.col(top, c("frac_protein_altering"))))
  gstr(
    "Credible-set coding annotation covered {fmt_int(n)} credible {pluralise('set', n)}; ",
    "{fmt_int(nflag)} carried at least half of their posterior inclusion probability on ",
    "protein-altering variants. The credible set with the greatest protein-altering share ",
    "({fmt_pct(tf[1], opt)}) implicated {if (!is.null(tg) && nzchar(as.character(tg[1]))) tg[1] else 'an unannotated gene'} ",
    "{.tref('coding', 'credset_coding', 'Effector-genes tab')}."
  )
}

results_caldera <- function(ctx, g, meta) {
  d <- pluck(g, "caldera"); if (is.null(d)) return(NULL)
  d <- as.data.frame(d); if (nrow(d) == 0) return(NULL)
  opt <- ctx$opt
  d$caldera <- suppressWarnings(as.numeric(d$caldera))
  d <- d[is.finite(d$caldera), , drop = FALSE]
  if (nrow(d) == 0) return(gstr("CALDERA produced no scored genes {.tref('caldera', 'caldera', 'Effector-genes tab')}."))
  ncs <- nrow(unique(d[, intersect(c("locus", "cs", "L"), names(d)), drop = FALSE]))
  top <- d[which.max(d$caldera), , drop = FALSE]
  tg <- .col(top, c("gene"))
  gstr(
    "CALDERA prioritised candidate causal genes across {fmt_int(ncs)} credible ",
    "{pluralise('set', ncs)}. The highest single-gene causal probability was ",
    "{fmt_num(top$caldera[1], opt)} for {if (!is.null(tg)) tg[1] else 'the top-ranked gene'} ",
    "{.tref('caldera', 'caldera', 'Effector-genes tab')}."
  )
}

# ---- enrichment / pathway / tissue ------------------------------------------

.enrich_line <- function(ctx, df, name_col, analysis, block_id) {
  if (is.null(df) || nrow(df) == 0) return(gstr("{analysis} returned no results."))
  n <- nrow(df); nsig <- count_below(df, "P.FDR", ALPHA(ctx))
  if (nsig == 0) return(gstr("{analysis} tested {fmt_int(n)} sets; none were FDR-significant."))
  top <- .top(df, "P", 1L); lab <- .col(top, name_col)
  gstr("{analysis} tested {fmt_int(n)} sets, {fmt_int(nsig)} FDR-significant (top: {if (!is.null(lab)) lab[1] else 'NA'}, P.FDR = {fmt_p(top$P.FDR[1], ctx$opt)}).")
}

# A readable class label. ATC blocks store `ATC Code` + `ATC Description` separately
# (no combined `Name`), so build one; fall back to `Name` if a block ever has it.
.atc_label <- function(d) {
  if ("Name" %in% names(d)) return(as.character(d[["Name"]]))
  if (all(c("ATC Code", "ATC Description") %in% names(d)))
    return(paste0(d[["ATC Code"]], ": ", d[["ATC Description"]]))
  if ("ATC Code" %in% names(d)) return(as.character(d[["ATC Code"]]))
  rep(NA_character_, nrow(d))
}

# ATC level of each row: the `Level` column when present (L2/L3/L4), else L3
# (GCSC and pre-per-level bundles have no `Level` column and are L3-only).
.atc_levels_of <- function(d) {
  if ("Level" %in% names(d)) return(toupper(as.character(d[["Level"]])))
  rep("L3", nrow(d))
}

# Summarise one ATC test (its blocks may span engines/panels - e.g. VIF-OLS has a MAGMA
# and a TWAS-GSEA block, each possibly L2/L3/L4). FDR is corrected WITHIN each ATC level,
# so report the distinct FDR-significant class count per level separately rather than
# pooled across levels; within a level the distinct classes are unioned across engines.
# Also name the single most significant class overall (with its level). NULL if not run.
.atc_method_line <- function(ctx, blocks, label) {
  blocks <- Filter(function(d) !is.null(d) && nrow(d) > 0, blocks)
  if (length(blocks) == 0) return(NULL)
  a <- ALPHA(ctx)
  # (level, label) for every FDR-significant row, across all blocks
  hits <- do.call(rbind, lapply(blocks, function(d) {
    if (!"P.FDR" %in% names(d)) return(NULL)
    keep <- which(suppressWarnings(as.numeric(d[["P.FDR"]])) < a)
    if (!length(keep)) return(NULL)
    data.frame(level = .atc_levels_of(d)[keep], lab = .atc_label(d)[keep],
               stringsAsFactors = FALSE)
  }))
  if (is.null(hits) || nrow(hits) == 0)
    return(gstr("{label} ATC-class enrichment found no FDR-significant classes."))
  hits <- hits[!is.na(hits$lab), , drop = FALSE]
  # levels the test actually covers, in order (so a 0-count tested level still shows)
  levels_tested <- intersect(c("L2", "L3", "L4"),
                             unique(unlist(lapply(blocks, .atc_levels_of))))
  per <- vapply(levels_tested, function(L)
    length(unique(hits$lab[hits$level == L])), integer(1))
  # most significant class overall, with the ATC level it was found at
  tops <- Filter(function(t) !is.null(t) && nrow(t) > 0, lapply(blocks, function(d)
    if (all(c("P", "P.FDR") %in% names(d))) .top(d, "P", 1L) else NULL))
  best <- tops[[ which.min(vapply(tops, function(t) as.numeric(t$P[1]), numeric(1))) ]]
  lab  <- .atc_label(best); blev <- .atc_levels_of(best)[1]
  counts <- if (length(levels_tested) == 1L)
    gstr("{fmt_int(per[[1]])} FDR-significant ATC class{if (per[[1]] == 1L) '' else 'es'} (at {levels_tested})")
  else
    gstr("FDR-significant classes by ATC level - ",
         "{paste(sprintf('%s: %s', levels_tested, vapply(per, fmt_int, character(1))), collapse = ', ')}")
  gstr("{label} ATC-class enrichment found {counts} (top: {if (length(lab)) lab[1] else 'NA'} ",
       "at {blev}, P.FDR = {fmt_p(best$P.FDR[1], ctx$opt)}).")
}

# Present the three ATC tests (Wilcoxon, VIF-OLS, GLS) in parallel - one sentence each,
# for whichever ran.
.atc_results_line <- function(ctx, g) {
  lines <- c(
    .atc_method_line(ctx, list(pluck(g, "tx", "atc", "magma"), pluck(g, "tx", "atc", "twas_gsea"),
                               pluck(g, "tx", "atc", "twas_gsea_nondir"), pluck(g, "tx", "atc", "gcsc")),
                     "Wilcoxon"),
    .atc_method_line(ctx, list(pluck(g, "tx", "atc_vif"), pluck(g, "tx", "atc_vif_magma")), "VIF-OLS"),
    .atc_method_line(ctx, list(pluck(g, "tx", "atc_gls"), pluck(g, "tx", "atc_gls_magma")), "GLS"))
  if (length(lines) == 0) return(NULL)
  paste(lines, collapse = " ")
}

results_enrichment <- function(ctx, g, meta) {
  lines <- character(0)
  md <- pluck(g, "tx", "drug", "magma"); if (!is.null(md)) lines <- c(lines, .enrich_line(ctx, md, c("Name"), "MAGMA drug enrichment", "tx/drug/magma"))
  gd <- pluck(g, "tx", "drug", "twas_gsea"); if (!is.null(gd)) lines <- c(lines, .enrich_line(ctx, gd, c("Name"), "TWAS-GSEA drug enrichment", "tx/drug/twas_gsea"))
  cd <- pluck(g, "tx", "drug", "gcsc"); if (!is.null(cd)) lines <- c(lines, .enrich_line(ctx, cd, c("Name"), "GCSC drug enrichment", "tx/drug/gcsc"))
  cm <- pluck(g, "tx", "cmap", "drug"); if (!is.null(cm)) lines <- c(lines, .enrich_line(ctx, cm, c("Name"), "CMAP signature enrichment", "tx/cmap/drug"))
  atc <- .atc_results_line(ctx, g); if (!is.null(atc)) lines <- c(lines, atc)
  if (length(lines) == 0) return(NULL)
  paste0(paste(lines, collapse = " "),
         gstr(" (see the Drug enrichment tab of the Output Viewer.)"))}

results_pathway <- function(ctx, g, meta) {
  mg <- pluck(g, "tx", "pathway", "magma"); gs <- pluck(g, "tx", "pathway", "twas_gsea")
  if (is.null(mg) && is.null(gs)) return(NULL)
  lines <- character(0)
  if (!is.null(mg)) lines <- c(lines, .enrich_line(ctx, mg, c("Name"), "MAGMA pathway enrichment", "tx/pathway/magma"))
  if (!is.null(gs)) lines <- c(lines, .enrich_line(ctx, gs, c("Name"), "TWAS-GSEA pathway enrichment", "tx/pathway/twas_gsea"))
  paste0(paste(lines, collapse = " "), " (see the Pathway tab of the Output Viewer.)")}

results_brainspan <- function(ctx, g, meta) {
  bs <- pluck(g, "tissue", "brainspan"); if (is.null(bs)) return(NULL)
  opt <- ctx$opt
  one <- function(d, plural) {
    if (is.null(d) || is.null(d$res) || nrow(d$res) == 0) return(NULL)
    res <- d$res; n <- nrow(res); nsig <- count_below(res, "P.FDR", ALPHA(ctx))
    if (nsig == 0) return(gstr("none of the {fmt_int(n)} {plural} was FDR-significant"))
    top <- .top(res, "P", 1L); lab <- .col(top, c("Label"))
    keep <- d$keep
    kc <- if (!is.null(keep) && length(keep) > 0) gstr("; after conditional analysis {fmt_int(length(keep))} remained ({oxford(as.character(keep))})") else ""
    gstr("{fmt_int(nsig)} of the {fmt_int(n)} {plural} {was_were(nsig)} FDR-significant, the most enriched being ",
         "{if (!is.null(lab)) lab[1] else 'NA'} (P = {fmt_p(top$P[1], opt)}, P.FDR = {fmt_p(top$P.FDR[1], opt)}){kc}")
  }
  st <- one(bs$stage, "developmental stages")
  ag <- one(bs$age, "ages")
  lines <- c(if (!is.null(st)) gstr("In MAGMA brain developmental-stage enrichment (BrainSpan), {st}."),
             if (!is.null(ag)) gstr("{if (is.null(st)) 'In MAGMA brain developmental-stage enrichment (BrainSpan) at the age level' else 'At the age level'}, {ag}."))
  if (length(lines) == 0) return(NULL)
  gstr("{paste(lines, collapse = ' ')} ",
       "{.tref('brainspan', 'tissue', 'Developmental stage tab')}")
}

results_tissue <- function(ctx, g, meta) {
  d <- pluck(g, "tissue", "specific"); if (is.null(d) || is.null(d$res)) return(NULL)
  res <- d$res; n <- nrow(res); opt <- ctx$opt
  nsig <- count_below(res, "P.FDR", ALPHA(ctx))
  keep <- d$keep
  keep_clause <- if (!is.null(keep) && length(keep) > 0) gstr(" After conditional analysis, {fmt_int(length(keep))} tissue(s) remained: {oxford(as.character(keep))}.") else ""
  if (n == 0) return(gstr("No tissues were tested for enrichment {.tref('tissue', 'tissue', 'Tissue tab')}."))
  if (nsig == 0) return(gstr("MAGMA tissue enrichment tested {fmt_int(n)} tissues; none were FDR-significant {.tref('tissue', 'tissue', 'Tissue tab')}."))
  top <- .top(res, "P", 1L); lab <- .col(top, c("Tissue"))
  gstr(
    "MAGMA tissue enrichment tested {fmt_int(n)} tissues; {fmt_int(nsig)} {was_were(nsig)} ",
    "FDR-significant. The most enriched was {if (!is.null(lab)) lab[1] else 'NA'} ",
    "(P = {fmt_p(top$P[1], opt)}, P.FDR = {fmt_p(top$P.FDR[1], opt)}).{keep_clause} ",
    "{.tref('tissue', 'tissue', 'Tissue tab')}"
  )}
