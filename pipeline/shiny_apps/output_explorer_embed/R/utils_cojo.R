# COJO lead-variant table helpers (pure; no Shiny), shared by the Lead variants
# tab and tested in tests/test_cojo_table.R.
#
# snp_assoc$cojo carries the MARGINAL GWAS statistics (BETA / SE / P) for each
# COJO-selected SNP plus the joint ones (pJ; bJ / bJ_se since process_cojo.R kept
# them, LD_r for GCTA-COJO only). Every row is a joint signal (pJ < 5e-8), but
# some are not genome-wide significant marginally (P >= 5e-8) - often an artefact
# of LD-reference mismatch. Older bundles lack bJ / bJ_se; pre-pJ bundles fall
# back to P for significance.

COJO_MARGINAL_P <- 5e-8

# Protein-coding-only version of a NearestGene string ("SYMBOL (+12kb), ...",
# all genes within the window, nearest first): keep entries whose symbol is in
# pc_symbols, else 'None'. Equivalent to the pipeline's NearestGeneProteinCoding
# column (identical on all SCZ clump + COJO leads); used for older bundles that
# lack that column.
nearest_gene_pc <- function(x, pc_symbols) {
  vapply(as.character(x), function(s) {
    if (is.na(s) || s %in% c("", "None", "NA")) return("None")
    parts <- strsplit(s, ", ", fixed = TRUE)[[1]]
    keep <- parts[sub(" \\(.*$", "", parts) %in% pc_symbols]
    if (length(keep)) paste(keep, collapse = ", ") else "None"
  }, character(1), USE.NAMES = FALSE)
}

cojo_lead_table <- function(d, p_thr = 5e-8, hide_marginal_nonsig = TRUE, pc_only = FALSE,
                            pc_symbols = NULL) {
  d <- data.table::as.data.table(d)
  # Optional nearest PROTEIN-CODING gene, swapped into the single NearestGene
  # column: the process_cojo.R companion column, or (older bundles) derived from
  # NearestGene with the viewer's gene reference.
  if (isTRUE(pc_only)) {
    if ("NearestGeneProteinCoding" %in% names(d))
      d$NearestGene <- d$NearestGeneProteinCoding
    else if (length(pc_symbols) && "NearestGene" %in% names(d))
      d$NearestGene <- nearest_gene_pc(d$NearestGene, pc_symbols)
  }
  pj_col <- if ("pJ" %in% names(d)) "pJ" else "P"
  pj <- suppressWarnings(as.numeric(d[[pj_col]]))
  d <- d[!is.na(pj) & pj < p_thr]
  marginal_gws <- suppressWarnings(as.numeric(d$P)) < COJO_MARGINAL_P
  d$Marginal_GWS <- ifelse(marginal_gws, "Yes", "No")
  n_joint <- nrow(d); n_marginal <- sum(marginal_gws, na.rm = TRUE)
  if (isTRUE(hide_marginal_nonsig)) d <- d[d$Marginal_GWS == "Yes"]
  # Marginal_GWS sits beside pJ so the flag stays in view; NearestGene last.
  cols <- c("CHR", "BP", "SNP", "A1", "A2", "BETA", "SE", "P", "bJ", "bJ_se",
            "pJ", "Marginal_GWS", "LD_r", "FREQ", "REF.FREQ", "NearestGene")
  d <- d[, intersect(cols, names(d)), with = FALSE]
  d <- d[order(d$CHR, d$BP)]
  list(table = d, n_joint = n_joint, n_marginal = n_marginal,
       n_flagged = n_joint - n_marginal,
       hidden = isTRUE(hide_marginal_nonsig))
}

cojo_caption <- function(x, p_thr = 5e-8) {
  thr <- format(p_thr, scientific = TRUE)
  flagged <- if (x$n_flagged == 0) "none flagged" else
    paste0(x$n_flagged, " flagged with marginal P ≥ ", format(COJO_MARGINAL_P, scientific = TRUE),
           if (x$hidden) " (hidden)" else " (shown, highlighted)")
  paste0("COJO: ", x$n_joint, " conditionally independent signal",
         if (x$n_joint == 1) "" else "s", " at joint P < ", thr, "; ",
         x$n_marginal, " also genome-wide significant in the marginal GWAS (P < ",
         format(COJO_MARGINAL_P, scientific = TRUE), "); ", flagged, ".")
}
