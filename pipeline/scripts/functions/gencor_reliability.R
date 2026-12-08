# Reliability of LDSC genetic correlations, following LD Hub (Zheng et al. 2017,
# Bioinformatics 33:272-279, doi:10.1093/bioinformatics/btw613). For each trait in a pair:
#   Unreliable - SNP-h2 Z < 1.5, or mean chi^2 <= 1.02
#   Caution    - SNP-h2 Z < 4 (LD Hub's "optimal" threshold), or LDSC intercept outside
#                0.9-1.1. The intercept is caution only: in very large modern GWAS an
#                intercept > 1.1 can reflect sample size / polygenicity rather than
#                confounding, and < 0.9 usually means genomic control was applied.
# A pair takes the worse status of its two traits. The diagnostics are read from the
# per-pair LDSC --rg logs, which report h2, mean chi^2 and intercept for both traits.
#
# Two identical copies: pipeline/scripts/functions/gencor_reliability.R (used when the
# rG results CSV is written) and shiny_apps/output_explorer_embed/R/utils_gencor_reliability.R
# (fallback for bundles packaged before these columns existed). Keep them identical;
# tests/testthat/test-gencor-reliability.R checks this.

GENCOR_REL <- list(h2z_min = 1.5, h2z_opt = 4, chi2_max = 1.02, int_lo = 0.9, int_hi = 1.1)

GENCOR_REL_COLS <- c("h2_z_1", "mean_chi2_1", "intercept_1",
                     "h2_z_2", "mean_chi2_2", "intercept_2",
                     "reliability", "reliability_note")

# Per-trait diagnostics from the lines of one LDSC --rg log. Trait 1 is the primary
# (submitted) GWAS, trait 2 the reference / other GWAS. Missing values stay NA.
gencor_log_diagnostics <- function(lines) {
  out <- setNames(as.list(rep(NA_real_, 6)), GENCOR_REL_COLS[1:6])
  if (length(lines) == 0) return(out)
  hdr <- grep("^Heritability of phenotype", lines)
  stops <- c(hdr, grep("^Genetic Covariance|^Genetic Correlation|^Summary of Genetic", lines),
             length(lines) + 1L)
  num <- function(x) suppressWarnings(as.numeric(sub(" .*", "", sub("^[^:]*: *", "", x))))
  for (k in seq_len(min(2L, length(hdr)))) {
    end <- min(stops[stops > hdr[k]]) - 1L
    sec <- lines[hdr[k]:end]
    h2 <- grep("^Total Observed scale h2:", sec, value = TRUE)[1]
    if (!is.na(h2)) {
      est <- num(h2)
      se <- suppressWarnings(as.numeric(sub("\\).*", "", sub(".*\\(", "", h2))))
      if (!is.na(est) && !is.na(se) && se > 0) out[[paste0("h2_z_", k)]] <- est / se
    }
    out[[paste0("mean_chi2_", k)]] <- num(grep("^Mean Chi\\^2:", sec, value = TRUE)[1])
    out[[paste0("intercept_", k)]] <- num(grep("^Intercept:", sec, value = TRUE)[1])
  }
  out
}

# Status and reasons for one trait. `who` names it in the reasons ("this GWAS", ...).
gencor_trait_reliability <- function(z, chi2, int, who) {
  bad <- c(
    if (!is.na(z) && z < GENCOR_REL$h2z_min)
      sprintf("%s SNP-h² Z = %.1f (< %s)", who, z, GENCOR_REL$h2z_min),
    if (!is.na(chi2) && chi2 <= GENCOR_REL$chi2_max)
      sprintf("%s mean χ² = %.3f (≤ %s)", who, chi2, GENCOR_REL$chi2_max))
  caution <- c(
    if (!is.na(z) && z >= GENCOR_REL$h2z_min && z < GENCOR_REL$h2z_opt)
      sprintf("%s SNP-h² Z = %.1f (< %s)", who, z, GENCOR_REL$h2z_opt),
    if (!is.na(int) && (int < GENCOR_REL$int_lo || int > GENCOR_REL$int_hi))
      sprintf("%s LDSC intercept = %.2f (outside %s–%s)", who, int, GENCOR_REL$int_lo, GENCOR_REL$int_hi))
  status <- if (length(bad)) "Unreliable" else if (length(caution)) "Caution" else "OK"
  list(status = status, reasons = c(bad, caution))
}

# Add the diagnostic + reliability columns to an rG results table (needs `name` and
# `rg`). `logs` is a list of log line vectors named by `name`. Rows without an rG
# estimate get reliability NA. `who` labels trait 1 / trait 2 in the notes.
gencor_add_reliability <- function(tab, logs, who = c("this GWAS", "reference GWAS")) {
  if (is.null(tab) || nrow(tab) == 0) return(tab)
  diag <- lapply(as.character(tab$name), function(n) gencor_log_diagnostics(logs[[n]] %||% character(0)))
  for (col in GENCOR_REL_COLS[1:6]) tab[[col]] <- vapply(diag, function(d) d[[col]], numeric(1))
  rank <- c(OK = 1L, Caution = 2L, Unreliable = 3L)
  rel <- lapply(seq_len(nrow(tab)), function(i) {
    if (is.na(tab$rg[i])) return(list(status = NA_character_, note = NA_character_))
    a <- gencor_trait_reliability(tab$h2_z_1[i], tab$mean_chi2_1[i], tab$intercept_1[i], who[1])
    b <- gencor_trait_reliability(tab$h2_z_2[i], tab$mean_chi2_2[i], tab$intercept_2[i], who[2])
    status <- names(rank)[max(rank[a$status], rank[b$status])]
    list(status = status, note = if (status == "OK") "" else paste(c(a$reasons, b$reasons), collapse = "; "))
  })
  tab$reliability      <- vapply(rel, function(r) r$status, character(1))
  tab$reliability_note <- vapply(rel, function(r) r$note, character(1))
  tab
}

# Add the columns only if absent (bundles packaged before they existed).
gencor_ensure_reliability <- function(tab, logs, who = c("this GWAS", "reference GWAS")) {
  if (is.null(tab) || nrow(tab) == 0 || all(GENCOR_REL_COLS %in% names(tab))) return(tab)
  gencor_add_reliability(tab, logs %||% list(), who)
}

# The submitted GWAS's own status (it affects every pair): median diagnostics over
# its pairs (they differ only through the SNP overlap with each partner).
gencor_primary_reliability <- function(tab) {
  if (is.null(tab) || nrow(tab) == 0 || !"h2_z_1" %in% names(tab)) return(NULL)
  med <- function(x) if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
  z <- med(tab$h2_z_1); chi2 <- med(tab$mean_chi2_1); int <- med(tab$intercept_1)
  r <- gencor_trait_reliability(z, chi2, int, "this GWAS")
  list(status = r$status, reasons = r$reasons, h2_z = z, mean_chi2 = chi2, intercept = int)
}

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a
