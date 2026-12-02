# Ancestry matching between a GWAS population and a molecular-QTL panel.
#
# ONE place for the rule, so the treatment of admixed / multi-ancestry panels is
# configurable here and nowhere else (see CONTRIBUTING.md "Adding a QTL panel").
#
# A panel whose ancestry does NOT match the GWAS population can never be "high
# confidence": for a mismatch the cross-ancestry colocalisation (FUSION COLOC)
# and heterogeneity (SMR HEIDI) statistics are not valid and are suppressed by
# the packaging step. A match is eligible under the existing FDR+COLOC/HEIDI
# criteria.
#
# Decisions (2026-12-02):
#   * Exact GenoDisc pop-code equality => "match".
#   * A multi-ancestry panel ancestry = "multi:<c1,c2,...>" matches if the GWAS
#     population is one of its codes.
#   * An admixed panel (e.g. admixed African American, N=229) carries the single
#     closest super-population code (AFR) as its `ancestry`, so an AFR GWAS is a
#     full match. The admixture caveat lives in `training_population` + the docs,
#     NOT in this flag.

# Returns one of "match", "mismatch", or "unknown" (when panel ancestry is
# missing - e.g. a pre-registry bundle; callers treat "unknown" as assumed-EUR
# and clearly label it).
ancestry_match <- function(gwas_pop, panel_ancestry, training_population = NA_character_) {
  if (is.null(gwas_pop) || is.na(gwas_pop) || !nzchar(gwas_pop) ||
      is.null(panel_ancestry) || is.na(panel_ancestry) || !nzchar(panel_ancestry)) {
    return("unknown")
  }
  gwas_pop <- toupper(trimws(as.character(gwas_pop)))
  panel_ancestry <- trimws(as.character(panel_ancestry))

  if (startsWith(panel_ancestry, "multi:")) {
    codes <- toupper(trimws(strsplit(sub("^multi:", "", panel_ancestry), ",")[[1]]))
    codes <- codes[nzchar(codes)]
    return(if (gwas_pop %in% codes) "match" else "mismatch")
  }

  if (identical(gwas_pop, toupper(panel_ancestry))) "match" else "mismatch"
}

# Vectorised over a character vector of panel ancestries (one GWAS population).
ancestry_match_vec <- function(gwas_pop, panel_ancestry, training_population = NA_character_) {
  vapply(seq_along(panel_ancestry),
         function(i) ancestry_match(gwas_pop, panel_ancestry[i],
                                    if (length(training_population) >= i) training_population[i] else NA_character_),
         character(1))
}
