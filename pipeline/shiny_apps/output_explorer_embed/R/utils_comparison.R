# Cross-GWAS comparison data layer
#
# All views in comparison mode read a single long data.table produced by
# build_comparison_long(). Filtering and pivoting is done on that tibble,
# never on the raw package. Column semantics:
#
#   gwas          character   GWAS name (matches gd_gwas())
#   entity_type   character   "tissue" | "atc" | (later) "gene" | "locus" | "drug"
#   entity_id     character   canonical identifier (Tissue name, ATC code, gene symbol, ...)
#   entity_label  character   human-readable label (may equal entity_id)
#   method        character   scoring method (e.g. "MAGMA-tissue", "TWAS-GSEA-ATC")
#   panel         character   panel name where applicable, NA otherwise
#   statistic     numeric     effect / z-like statistic where available
#   se            numeric     standard error where available
#   p             numeric     nominal p-value
#   fdr           numeric     FDR-adjusted p-value
#   evidence      logical     module-specific formal-evidence flag (e.g. tissue "retained")
#   direction     character   "matches" | "opposes" | other (from Direction column)
#   reversal_z    numeric     drug-signature reversal z (TWAS-GSEA only)
#   n_units       integer     count within the entity (N Gene, N Drugs, ...)

.gd_long_cols <- c(
  "gwas", "entity_type", "entity_id", "entity_label",
  "method", "panel", "statistic", "se", "p", "fdr",
  "evidence", "direction", "reversal_z", "n_units", "atc_test", "level"
)

.gd_empty_long <- function() {
  data.table::data.table(
    gwas         = character(0),
    entity_type  = character(0),
    entity_id    = character(0),
    entity_label = character(0),
    method       = character(0),
    panel        = character(0),
    statistic    = numeric(0),
    se           = numeric(0),
    p            = numeric(0),
    fdr          = numeric(0),
    evidence     = logical(0),
    direction    = character(0),
    reversal_z   = numeric(0),
    n_units      = integer(0),
    atc_test     = character(0),
    level        = character(0)
  )
}

.gd_long_row <- function(gwas, entity_type, entity_id, method,
                        entity_label = entity_id, panel = NA_character_,
                        statistic = NA_real_, se = NA_real_,
                        p = NA_real_, fdr = NA_real_,
                        evidence = NA, direction = NA_character_,
                        reversal_z = NA_real_, n_units = NA_integer_,
                        atc_test = NA_character_, level = NA_character_) {
  data.table::data.table(
    gwas         = as.character(gwas),
    entity_type  = as.character(entity_type),
    entity_id    = as.character(entity_id),
    entity_label = as.character(entity_label),
    method       = as.character(method),
    panel        = as.character(panel),
    statistic    = as.numeric(statistic),
    se           = as.numeric(se),
    p            = as.numeric(p),
    fdr          = as.numeric(fdr),
    evidence     = as.logical(evidence),
    direction    = as.character(direction),
    reversal_z   = as.numeric(reversal_z),
    n_units      = as.integer(n_units),
    atc_test     = as.character(atc_test),
    level        = as.character(level)
  )
}

.gd_long_tissue <- function(gd, gwas) {
  spec <- safe_access(gd_read(gd, gwas, "tissue"), "specific")
  if (is.null(spec) || is.null(spec$res) || nrow(spec$res) == 0) return(NULL)
  d <- as.data.frame(spec$res)
  keep <- if (is.null(spec$keep)) character(0) else spec$keep
  n_units <- suppressWarnings(as.integer(d[["N Gene"]]))
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "tissue",
    entity_id    = d$Tissue,
    method       = "MAGMA-tissue",
    entity_label = d$Tissue,
    panel        = NA_character_,
    statistic    = suppressWarnings(as.numeric(d$BETA)),
    se           = suppressWarnings(as.numeric(d$SE)),
    p            = suppressWarnings(as.numeric(d$P)),
    fdr          = suppressWarnings(as.numeric(d$P.FDR)),
    evidence     = d$Tissue %in% keep,
    n_units      = n_units
  )
}

# BrainSpan developmental-stage enrichment (type 'stage' | 'age'); same shape as
# tissue rows, method "BrainSpan-<type>", entity_type "brainspan".
.gd_long_brainspan <- function(gd, gwas, type) {
  bs <- safe_access(safe_access(gd_read(gd, gwas, "tissue"), "brainspan"), type)
  if (is.null(bs) || is.null(bs$res) || nrow(bs$res) == 0) return(NULL)
  d <- as.data.frame(bs$res)
  keep <- if (is.null(bs$keep)) character(0) else bs$keep
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "brainspan",
    entity_id    = d$Label,
    method       = paste0("BrainSpan-", type),
    entity_label = d$Label,
    panel        = NA_character_,
    statistic    = suppressWarnings(as.numeric(d$BETA)),
    se           = suppressWarnings(as.numeric(d$SE)),
    p            = suppressWarnings(as.numeric(d$P)),
    fdr          = suppressWarnings(as.numeric(d$P.FDR)),
    evidence     = d$Label %in% keep,
    n_units      = suppressWarnings(as.integer(d[["N Gene"]]))
  )
}

# Map one ATC-enrichment block (VIF / GLS / legacy-Wilcoxon; MAGMA or TWAS-GSEA) to long rows,
# tagged with atc_test (method) and level so the compare view can toggle both. Model-based (VIF/GLS)
# blocks carry a Level column (L2/L3/L4) — carried through as `level`; legacy Wilcoxon has no Level
# column and is L3-only, so its rows are tagged level = "L3". The compare view filters downstream.
.gd_atc_long_from_block <- function(df, gwas, engine, atc_test) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df <- as.data.frame(df)
  is_magma <- engine == "magma"
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "atc",
    entity_id    = df[["ATC Code"]],
    method       = if (is_magma) "MAGMA-ATC" else "TWAS-GSEA-ATC",
    entity_label = paste0(df[["ATC Code"]], ": ", df[["ATC Description"]]),
    panel        = if (is_magma) NA_character_ else as.character(df$Panel),
    statistic    = if (is_magma) NA_real_ else suppressWarnings(as.numeric(df$Estimate)),
    p            = suppressWarnings(as.numeric(df$P)),
    fdr          = suppressWarnings(as.numeric(df$P.FDR)),
    direction    = if (is_magma) NA_character_ else as.character(df$Direction),
    reversal_z   = if (is_magma) NA_real_ else suppressWarnings(as.numeric(df$Reversal_Z)),
    n_units      = suppressWarnings(as.integer(df[["N Drugs"]])),
    atc_test     = atc_test,
    level        = if ("Level" %in% names(df)) as.character(df$Level) else "L3"
  )
}

.gd_long_atc_magma <- function(gd, gwas) {
  parts <- list(
    .gd_atc_long_from_block(gd_read(gd, gwas, "tx/atc_vif_magma"),             gwas, "magma", "vif"),
    .gd_atc_long_from_block(gd_read(gd, gwas, "tx/atc_gls_magma"),             gwas, "magma", "gls"),
    .gd_atc_long_from_block(safe_access(gd_read(gd, gwas, "tx/atc"), "magma"), gwas, "magma", "legacy")
  )
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0) return(NULL)
  data.table::rbindlist(parts, use.names = TRUE)
}

# The NearestGene column in snp_assoc$clump / $cojo is a comma-separated list
# of neighbouring gene annotations, e.g.:
#   "C1orf222, TMEM52 (+24.56kb), CALML6 (+26.53kb)"
# The first entry has no distance suffix (it is inside / directly beside the
# lead SNP). Extract just that first gene as the canonical locus label so
# rows match across GWAS.
.gd_first_nearest_gene <- function(x) {
  first <- sub(",.*$", "", x)
  first <- sub("\\s*\\([-+][0-9.]+\\s*kb\\)\\s*$", "", first)
  trimws(first)
}

.gd_long_locus_clump <- function(gd, gwas) {
  d <- safe_access(gd_read(gd, gwas, "snp_assoc"), "clump")
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d <- as.data.frame(d)
  gene <- .gd_first_nearest_gene(d$NearestGene)
  missing <- is.na(gene) | !nzchar(gene) | tolower(gene) == "none"
  gene[missing] <- d$SNP[missing]
  # Drop duplicate (gene) hits per GWAS: keep the row with the smallest p.
  ord <- order(suppressWarnings(as.numeric(d$P)), na.last = TRUE)
  d <- d[ord, , drop = FALSE]
  gene <- gene[ord]
  dup <- duplicated(gene)
  d <- d[!dup, , drop = FALSE]; gene <- gene[!dup]
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "locus",
    entity_id    = gene,
    method       = "clump",
    entity_label = gene,
    panel        = NA_character_,
    statistic    = suppressWarnings(as.numeric(d$BETA)),
    se           = suppressWarnings(as.numeric(d$SE)),
    p            = suppressWarnings(as.numeric(d$P)),
    fdr          = NA_real_,
    n_units      = 1L
  )
}

.gd_long_locus_cojo <- function(gd, gwas) {
  d <- safe_access(gd_read(gd, gwas, "snp_assoc"), "cojo")
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d <- as.data.frame(d)
  # COJO reports both marginal (P) and conditional-joint (pJ) p-values.
  # The pJ is what identifies signals that stay significant after
  # conditioning; that is the value users want to compare across traits.
  # As on the Lead variants tab (default), keep only signals that are also
  # genome-wide significant marginally: joint-only ones are often
  # LD-reference artefacts. Pre-pJ bundles carry no joint p, so no filter.
  if ("pJ" %in% names(d))
    d <- d[!is.na(suppressWarnings(as.numeric(d$P))) &
           suppressWarnings(as.numeric(d$P)) < 5e-8, , drop = FALSE]
  if (nrow(d) == 0) return(NULL)
  gene <- .gd_first_nearest_gene(d$NearestGene)
  missing <- is.na(gene) | !nzchar(gene) | tolower(gene) == "none"
  gene[missing] <- d$SNP[missing]
  pj <- suppressWarnings(as.numeric(d$pJ))
  ord <- order(pj, na.last = TRUE)
  d <- d[ord, , drop = FALSE]
  gene <- gene[ord]; pj <- pj[ord]
  dup <- duplicated(gene)
  d <- d[!dup, , drop = FALSE]; gene <- gene[!dup]; pj <- pj[!dup]
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "locus",
    entity_id    = gene,
    method       = "COJO",
    entity_label = gene,
    panel        = NA_character_,
    # Joint effect to match pJ (bJ / bJ_se); older bundles only have the marginal BETA / SE.
    statistic    = suppressWarnings(as.numeric(if ("bJ" %in% names(d)) d$bJ else d$BETA)),
    se           = suppressWarnings(as.numeric(if ("bJ_se" %in% names(d)) d$bJ_se else d$SE)),
    p            = pj,
    fdr          = NA_real_,
    n_units      = 1L
  )
}

.gd_long_gene_magma <- function(gd, gwas) {
  m <- gd_read(gd, gwas, "mol_assoc/magma")
  if (is.null(m) || nrow(m) == 0) return(NULL)
  m <- as.data.frame(m)
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "gene",
    entity_id    = m$ID,
    method       = "MAGMA-gene",
    entity_label = m$ID,
    panel        = NA_character_,
    p            = suppressWarnings(as.numeric(m$P)),
    fdr          = suppressWarnings(as.numeric(m$P.FDR))
  )
}

.gd_long_gene_twas_fusion <- function(gd, gwas) {
  r <- safe_access(gd_read(gd, gwas, "mol_assoc/exp/fusion"), "res")
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r <- as.data.frame(r)
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "gene",
    entity_id    = r[["Gene Symbol"]],
    method       = "TWAS-FUSION",
    entity_label = r[["Gene Symbol"]],
    panel        = as.character(r$PANEL),
    statistic    = suppressWarnings(as.numeric(r$TWAS.Z)),
    p            = suppressWarnings(as.numeric(r$TWAS.P)),
    fdr          = suppressWarnings(as.numeric(r$TWAS.P.FDR)),
    evidence     = as.logical(r$COLOC_logical)
  )
}

.gd_long_gene_smr_exp <- function(gd, gwas) {
  r <- safe_access(gd_read(gd, gwas, "mol_assoc/exp/smr"), "results")
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r <- as.data.frame(r)
  # HEIDI evidence: p_HEIDI > 0.05 supports colocalisation (no evidence of
  # heterogeneity). NA HEIDI cannot be interpreted as supportive.
  ev <- !is.na(r$p_HEIDI) & suppressWarnings(as.numeric(r$p_HEIDI)) > 0.05
  ev[is.na(r$p_HEIDI)] <- NA
  gene_id <- r[["Gene Symbol"]]
  gene_id[is.na(gene_id)] <- r[["Ensembl ID"]][is.na(gene_id)]
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "gene",
    entity_id    = gene_id,
    method       = "SMR-expression",
    entity_label = gene_id,
    panel        = as.character(r$PANEL),
    statistic    = suppressWarnings(as.numeric(r$b_SMR)),
    se           = suppressWarnings(as.numeric(r$se_SMR)),
    p            = suppressWarnings(as.numeric(r$p_SMR)),
    fdr          = suppressWarnings(as.numeric(r$p_SMR.FDR)),
    evidence     = ev
  )
}

.gd_long_gene_pwas_fusion <- function(gd, gwas) {
  r <- safe_access(gd_read(gd, gwas, "mol_assoc/protein/fusion"), "results")
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r <- as.data.frame(r)
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "gene",
    entity_id    = r[["Gene Symbol"]],
    method       = "PWAS-FUSION",
    entity_label = r[["Gene Symbol"]],
    panel        = as.character(r$PANEL),
    statistic    = suppressWarnings(as.numeric(r$pwas_all.Z)),
    p            = suppressWarnings(as.numeric(r$pwas_all.P)),
    fdr          = suppressWarnings(as.numeric(r$pwas_all.P.FDR)),
    evidence     = as.logical(r$COLOC_logical)
  )
}

.gd_long_gene_smr_prot <- function(gd, gwas) {
  r <- safe_access(gd_read(gd, gwas, "mol_assoc/protein/smr"), "results")
  if (is.null(r) || nrow(r) == 0) return(NULL)
  r <- as.data.frame(r)
  ev <- !is.na(r$p_HEIDI) & suppressWarnings(as.numeric(r$p_HEIDI)) > 0.05
  ev[is.na(r$p_HEIDI)] <- NA
  gene_id <- r[["Gene Symbol"]]
  gene_id[is.na(gene_id)] <- r[["Ensembl ID"]][is.na(gene_id)]
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "gene",
    entity_id    = gene_id,
    method       = "SMR-protein",
    entity_label = gene_id,
    panel        = as.character(r$PANEL),
    statistic    = suppressWarnings(as.numeric(r$b_SMR)),
    se           = suppressWarnings(as.numeric(r$se_SMR)),
    p            = suppressWarnings(as.numeric(r$p_SMR)),
    fdr          = suppressWarnings(as.numeric(r$p_SMR.FDR)),
    evidence     = ev
  )
}

.gd_long_drug_magma <- function(gd, gwas) {
  m <- safe_access(gd_read(gd, gwas, "tx/drug"), "magma")
  if (is.null(m) || nrow(m) == 0) return(NULL)
  m <- as.data.frame(m)
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "drug",
    entity_id    = m$Name,
    method       = "MAGMA-drug",
    entity_label = m$Name,
    panel        = NA_character_,
    statistic    = suppressWarnings(as.numeric(m$BETA)),
    se           = suppressWarnings(as.numeric(m$SE)),
    p            = suppressWarnings(as.numeric(m$P)),
    fdr          = suppressWarnings(as.numeric(m$P.FDR)),
    n_units      = suppressWarnings(as.integer(m[["N Genes"]]))
  )
}

.gd_long_drug_gsea <- function(gd, gwas) {
  g <- safe_access(gd_read(gd, gwas, "tx/drug"), "twas_gsea")
  if (is.null(g) || nrow(g) == 0) return(NULL)
  g <- as.data.frame(g)
  # Direction is authoritative for sign; do not derive from Estimate.
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "drug",
    entity_id    = g$Name,
    method       = "TWAS-GSEA-drug",
    entity_label = g$Name,
    panel        = as.character(g$Panel),
    statistic    = suppressWarnings(as.numeric(g$Estimate)),
    se           = suppressWarnings(as.numeric(g$SE)),
    p            = suppressWarnings(as.numeric(g$P)),
    fdr          = suppressWarnings(as.numeric(g$P.FDR)),
    direction    = as.character(g$Direction),
    reversal_z   = suppressWarnings(as.numeric(g$Reversal_Z)),
    n_units      = suppressWarnings(as.integer(g[["N Genes"]]))
  )
}

.gd_long_cmap_pert <- function(gd, gwas) {
  d <- safe_access(gd_read(gd, gwas, "tx/cmap"), "drug")
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d <- as.data.frame(d)
  # Reduction dims collapsed into one panel key so pick_best_per_cell can
  # take the min-P representative across cell / dose / time / panel per
  # (gwas, cmap_name).
  panel_key <- paste(d$Panel, d$cell_iname, d$pert_itime, d$pert_idose,
                      sep = " / ")
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "cmap",
    entity_id    = d$cmap_name,
    method       = "CMAP-perturbation",
    entity_label = d$cmap_name,
    panel        = panel_key,
    statistic    = suppressWarnings(as.numeric(d$Estimate)),
    se           = suppressWarnings(as.numeric(d$SE)),
    p            = suppressWarnings(as.numeric(d$P)),
    fdr          = suppressWarnings(as.numeric(d$P.FDR)),
    direction    = as.character(d$Direction),
    reversal_z   = suppressWarnings(as.numeric(d$Reversal_Z))
  )
}

.gd_long_cmap_moa <- function(gd, gwas) {
  d <- safe_access(gd_read(gd, gwas, "tx/cmap"), "moa")
  if (is.null(d) || nrow(d) == 0) return(NULL)
  d <- as.data.frame(d)
  panel_key <- paste(d$Panel, d$Cell_Line, sep = " / ")
  .gd_long_row(
    gwas         = gwas,
    entity_type  = "cmap",
    entity_id    = d$MOA,
    method       = "CMAP-MOA",
    entity_label = d$MOA,
    panel        = panel_key,
    statistic    = suppressWarnings(as.numeric(d$Estimate)),
    p            = suppressWarnings(as.numeric(d$P)),
    fdr          = suppressWarnings(as.numeric(d$P.FDR)),
    direction    = as.character(d$Direction),
    reversal_z   = suppressWarnings(as.numeric(d$Reversal_Z)),
    n_units      = suppressWarnings(as.integer(d[["N Drugs"]]))
  )
}

# Direction is authoritative for sign; do not derive from Estimate.
.gd_long_atc_gsea <- function(gd, gwas) {
  parts <- list(
    .gd_atc_long_from_block(gd_read(gd, gwas, "tx/atc_vif"),                       gwas, "gsea", "vif"),
    .gd_atc_long_from_block(gd_read(gd, gwas, "tx/atc_gls"),                       gwas, "gsea", "gls"),
    .gd_atc_long_from_block(safe_access(gd_read(gd, gwas, "tx/atc"), "twas_gsea"), gwas, "gsea", "legacy")
  )
  parts <- Filter(Negate(is.null), parts)
  if (length(parts) == 0) return(NULL)
  data.table::rbindlist(parts, use.names = TRUE)
}

#' Build the cross-GWAS long tibble
#'
#' Assembles one row per (gwas, entity_type, entity_id, method, panel) from the
#' per-GWAS blocks in `gd`. Views filter and pivot this once-built tibble; they
#' must not reach into the raw package. Missing blocks are skipped silently
#' (the block simply contributes zero rows).
#'
#' @param gd A gd_result opened with gd_open()
#' @param gwas_vec Character vector of GWAS names to include
#' @param entity_types Which entity types to populate. Phase 1 supports
#'   "tissue" and "atc".
#' @return data.table with the canonical long-format columns (see .gd_long_cols)
build_comparison_long <- function(gd, gwas_vec,
                                  entity_types = c("tissue", "atc", "gene",
                                                    "locus", "drug", "cmap")) {
  if (length(gwas_vec) == 0) return(.gd_empty_long())
  parts <- list()
  for (g in gwas_vec) {
    if ("tissue" %in% entity_types) parts[[length(parts) + 1L]] <- .gd_long_tissue(gd, g)
    if ("brainspan" %in% entity_types) {
      parts[[length(parts) + 1L]] <- .gd_long_brainspan(gd, g, "stage")
      parts[[length(parts) + 1L]] <- .gd_long_brainspan(gd, g, "age")
    }
    if ("atc"    %in% entity_types) {
      parts[[length(parts) + 1L]] <- .gd_long_atc_magma(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_atc_gsea(gd, g)
    }
    if ("gene"   %in% entity_types) {
      parts[[length(parts) + 1L]] <- .gd_long_gene_magma(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_gene_twas_fusion(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_gene_smr_exp(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_gene_pwas_fusion(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_gene_smr_prot(gd, g)
    }
    if ("locus"  %in% entity_types) {
      parts[[length(parts) + 1L]] <- .gd_long_locus_clump(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_locus_cojo(gd, g)
    }
    if ("drug"   %in% entity_types) {
      parts[[length(parts) + 1L]] <- .gd_long_drug_magma(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_drug_gsea(gd, g)
    }
    if ("cmap"   %in% entity_types) {
      parts[[length(parts) + 1L]] <- .gd_long_cmap_pert(gd, g)
      parts[[length(parts) + 1L]] <- .gd_long_cmap_moa(gd, g)
    }
  }
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0, parts)
  if (length(parts) == 0) return(.gd_empty_long())
  data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
}

#' Per-GWAS QC + power summary for the Overview tab
#'
#' Reads the lightweight metrics needed for the QC row. Missing values (e.g.
#' LDSC not run, focus block absent) become NA so the UI can render em-dashes.
#'
#' @return data.table with one row per GWAS: gwas, N, lambda_gc, h2, h2_se,
#'   n_sig_snp, n_snp_final
build_overview_qc <- function(gd, gwas_vec) {
  if (length(gwas_vec) == 0) {
    return(data.table::data.table(
      gwas = character(0), N = integer(0), lambda_gc = numeric(0),
      h2 = numeric(0), h2_se = numeric(0),
      n_sig_snp = integer(0), n_snp_final = integer(0)
    ))
  }
  rows <- lapply(gwas_vec, function(g) {
    qc <- gd_read(gd, g, "gwas_qc")
    focus_val <- safe_access(qc, "focus_dat", "val")
    cleaner_val <- safe_access(qc, "cleaner_dat", "val")
    ldsc_val <- safe_access(qc, "ldsc_dat", "val")

    # N: take a per-GWAS sample size from the clumping block if present,
    # otherwise fall back to NA. Clump rows all carry the same N.
    n_val <- NA_real_
    clump <- safe_access(gd_read(gd, g, "snp_assoc"), "clump")
    if (!is.null(clump) && nrow(clump) > 0 && "N" %in% names(clump)) {
      n_val <- suppressWarnings(max(as.numeric(clump$N), na.rm = TRUE))
      if (!is.finite(n_val)) n_val <- NA_real_
    }

    data.table::data.table(
      gwas        = g,
      N           = suppressWarnings(as.integer(n_val)),
      lambda_gc   = gd_qc_stat(qc, "lambda_gc"),
      h2          = if (!is.null(ldsc_val$obs_h2_est)) as.numeric(ldsc_val$obs_h2_est) else NA_real_,
      h2_se       = if (!is.null(ldsc_val$obs_h2_se)) as.numeric(ldsc_val$obs_h2_se) else NA_real_,
      n_sig_snp   = suppressWarnings(as.integer(gd_qc_stat(qc, "n_sig_snp"))),
      n_snp_final = if (!is.null(cleaner_val$n_snp_final))
                      suppressWarnings(as.integer(cleaner_val$n_snp_final))
                    else NA_integer_
    )
  })
  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

#' Per-GWAS yield row for the Overview tab
#'
#' Counts significant entities per GWAS given the sidebar's sig basis +
#' threshold. Loci and gene counts read from raw blocks (Phase 1 does not
#' populate those in the long tibble). Tissue and ATC counts read from the
#' long tibble (best-per-cell for panelled methods).
#'
#' @param long data.table from build_comparison_long()
#' @param gd,gwas_vec As for build_comparison_long()
#' @param sig_basis "fdr" or "p"
#' @param sig_threshold numeric (default 0.05)
build_overview_yield <- function(long, gd, gwas_vec,
                                  sig_basis = "fdr", sig_threshold = 0.05) {
  # sig_basis is retained in the signature for API stability but is
  # ignored — the Overview always counts FDR-significant entities.
  is_sig <- function(v) !is.na(v) & v < sig_threshold

  # High-confidence gene count for a per-panel-per-feature results table.
  # `fdr_col` is the FDR column name; `coloc_expr` is a quoted expression
  # evaluated inside the data.table with `.SD` — either COLOC_logical
  # (FUSION) or p_HEIDI > 0.05 (SMR). Returns count of UNIQUE gene
  # symbols meeting both thresholds across all panels.
  hc_gene_count <- function(dt, fdr_col, coloc_expr, id_col) {
    if (is.null(dt) || nrow(dt) == 0 || !(fdr_col %in% names(dt))) return(NA_integer_)
    fdr_ok   <- is_sig(suppressWarnings(as.numeric(dt[[fdr_col]])))
    coloc_ok <- eval(coloc_expr, envir = dt)
    ids <- dt[[id_col]][fdr_ok & !is.na(coloc_ok) & coloc_ok]
    length(unique(ids[!is.na(ids) & nzchar(as.character(ids))]))
  }

  rows <- lapply(gwas_vec, function(g) {
    # Loci: clumping runs at --clump-p1 1e-5, so the clump table is the suggestive
    # yield. Split into genome-wide significant (P < 5e-8) vs the full suggestive
    # count (P < 1e-5) so the "significant entities" table does not conflate them.
    clump <- safe_access(gd_read(gd, g, "snp_assoc"), "clump")
    clump_p <- if (!is.null(clump)) suppressWarnings(as.numeric(clump$P)) else numeric(0)
    n_loci_gw   <- if (!is.null(clump)) sum(clump_p < 5e-8, na.rm = TRUE) else NA_integer_
    n_loci_sugg <- if (!is.null(clump)) nrow(clump)                      else NA_integer_

    # TWAS-FUSION HC genes: TWAS.P.FDR < threshold AND COLOC_logical.
    twas <- safe_access(gd_read(gd, g, "mol_assoc/exp/fusion"), "res")
    n_twas_hc <- hc_gene_count(twas, "TWAS.P.FDR", quote(COLOC_logical), "Gene Symbol")

    # PWAS-FUSION HC genes: pwas_all.P.FDR < threshold AND COLOC_logical.
    # Block layout differs from TWAS-FUSION: SMR and protein-FUSION expose
    # their results table under "results" (not "res"). See gd_read layout.
    pwas <- safe_access(gd_read(gd, g, "mol_assoc/protein/fusion"), "results")
    n_pwas_hc <- hc_gene_count(pwas, "pwas_all.P.FDR", quote(COLOC_logical), "Gene Symbol")

    # SMR-eQTL HC genes: p_SMR.FDR < threshold AND p_HEIDI > 0.05.
    smr_e <- safe_access(gd_read(gd, g, "mol_assoc/exp/smr"), "results")
    n_smr_expr_hc <- hc_gene_count(smr_e, "p_SMR.FDR",
                                     quote(suppressWarnings(as.numeric(p_HEIDI)) > 0.05),
                                     "Gene Symbol")

    # SMR-pQTL HC genes: p_SMR.FDR < threshold AND p_HEIDI > 0.05.
    smr_p <- safe_access(gd_read(gd, g, "mol_assoc/protein/smr"), "results")
    n_smr_prot_hc <- hc_gene_count(smr_p, "p_SMR.FDR",
                                     quote(suppressWarnings(as.numeric(p_HEIDI)) > 0.05),
                                     "Gene Symbol")

    # SuSiE fine-mapping: count of unique genes containing a full 95%
    # credible set (L1 output).
    finemap <- gd_read(gd, g, "mol_assoc/finemap")
    finemap_ids <- safe_access(finemap, "L1")
    n_susie <- if (is.null(finemap_ids)) NA_integer_
                else length(unique(finemap_ids[!is.na(finemap_ids) & nzchar(as.character(finemap_ids))]))

    # Sig tissues: from long (MAGMA-tissue).
    t_slice <- long[gwas == g & method == "MAGMA-tissue"]
    n_tissues <- if (nrow(t_slice) > 0) sum(is_sig(t_slice$fdr)) else NA_integer_

    # Sig ATC classes: best-per-cell then count sig. Pinned to L3 (the canonical
    # ATC-class level) so the yield is unaffected by L2/L4 rows now carried in long.
    a_slice <- long[gwas == g & entity_type == "atc" & (is.na(level) | level == "L3")]
    n_atc <- if (nrow(a_slice) > 0) {
      best <- pick_best_per_cell(a_slice, c("gwas", "method", "entity_id"))
      sum(is_sig(best$fdr))
    } else NA_integer_

    # Sig drugs: best-per-cell across MAGMA-drug + TWAS-GSEA-drug, then
    # count unique drug entities significant in ANY method.
    d_slice <- long[gwas == g & entity_type == "drug"]
    n_drugs <- if (nrow(d_slice) > 0) {
      best <- pick_best_per_cell(d_slice, c("gwas", "method", "entity_id"))
      length(unique(best$entity_id[is_sig(best$fdr)]))
    } else NA_integer_

    data.table::data.table(
      gwas          = g,
      n_loci_gw     = suppressWarnings(as.integer(n_loci_gw)),
      n_loci_sugg   = suppressWarnings(as.integer(n_loci_sugg)),
      n_twas_hc     = suppressWarnings(as.integer(n_twas_hc)),
      n_pwas_hc     = suppressWarnings(as.integer(n_pwas_hc)),
      n_smr_expr_hc = suppressWarnings(as.integer(n_smr_expr_hc)),
      n_smr_prot_hc = suppressWarnings(as.integer(n_smr_prot_hc)),
      n_susie_hc    = suppressWarnings(as.integer(n_susie)),
      n_tissues_sig = suppressWarnings(as.integer(n_tissues)),
      n_atc_sig     = suppressWarnings(as.integer(n_atc)),
      n_drugs_sig   = suppressWarnings(as.integer(n_drugs))
    )
  })
  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

#' Reduce panel dimension by taking the smallest p per (group) cell
#'
#' For TWAS/PWAS/SMR-style entities that appear under multiple panels, pick the
#' row with the smallest p-value within each group. Ties on p keep the first
#' row (stable). Rows with NA p are dropped from the pick but reappear if the
#' whole group is NA.
pick_best_per_cell <- function(long, group_cols = c("gwas", "entity_id")) {
  if (nrow(long) == 0) return(long)
  dt <- data.table::copy(long)
  data.table::setorderv(dt, c(group_cols, "p"), na.last = TRUE)
  dt[, .SD[1L], by = group_cols]
}

#' Recurrence count: number of GWAS in which an entity is significant
#'
#' @param long already-filtered long tibble (typically after
#'   apply_comparison_filters()); one row per (gwas, entity_id) is assumed.
#' @return data.table with entity_id + recurrence + min_p, ordered by
#'   recurrence desc then min_p asc.
count_recurrence <- function(long) {
  if (nrow(long) == 0) {
    return(data.table::data.table(entity_id = character(0),
                                    recurrence = integer(0),
                                    min_p = numeric(0)))
  }
  long[, .(recurrence = .N, min_p = min(p, na.rm = TRUE)),
       by = entity_id][order(-recurrence, min_p)]
}

#' Pivot a long slice into a wide entity x GWAS matrix
#'
#' Enforces that the returned matrix has exactly `length(gwas_vec)` columns,
#' one per selected GWAS in the requested order, filled with NA where a GWAS
#' contributed no row. This guards against the "empty column silently
#' disappears" bug that has bitten the extraction scripts elsewhere.
#'
#' @param long data.table (already filtered/reduced to one row per
#'   (gwas, entity_id) — call pick_best_per_cell() first when needed)
#' @param values_col column name to place in cells (e.g. "fdr", "p", "statistic")
#' @param gwas_vec column order for the resulting matrix
#' @param entity_order optional character vector to force row order
#' @return numeric matrix with rownames = entity_id, colnames = gwas_vec
pivot_matrix <- function(long, values_col, gwas_vec, entity_order = NULL) {
  if (length(gwas_vec) == 0) {
    m <- matrix(numeric(0), nrow = 0, ncol = 0)
    return(m)
  }
  if (nrow(long) == 0) {
    m <- matrix(NA_real_, nrow = 0, ncol = length(gwas_vec))
    colnames(m) <- gwas_vec
    return(m)
  }
  ent <- if (!is.null(entity_order)) unique(entity_order) else unique(long$entity_id)
  m <- matrix(NA_real_, nrow = length(ent), ncol = length(gwas_vec),
              dimnames = list(ent, gwas_vec))
  ri <- match(long$entity_id, ent)
  ci <- match(long$gwas, gwas_vec)
  ok <- !is.na(ri) & !is.na(ci)
  m[cbind(ri[ok], ci[ok])] <- suppressWarnings(as.numeric(long[[values_col]][ok]))
  m
}

#' Same as pivot_matrix but for a character-valued column (direction, etc.)
pivot_matrix_chr <- function(long, values_col, gwas_vec, entity_order = NULL) {
  if (length(gwas_vec) == 0) return(matrix(character(0), nrow = 0, ncol = 0))
  if (nrow(long) == 0) {
    m <- matrix(NA_character_, nrow = 0, ncol = length(gwas_vec))
    colnames(m) <- gwas_vec
    return(m)
  }
  ent <- if (!is.null(entity_order)) unique(entity_order) else unique(long$entity_id)
  m <- matrix(NA_character_, nrow = length(ent), ncol = length(gwas_vec),
              dimnames = list(ent, gwas_vec))
  ri <- match(long$entity_id, ent)
  ci <- match(long$gwas, gwas_vec)
  ok <- !is.na(ri) & !is.na(ci)
  m[cbind(ri[ok], ci[ok])] <- as.character(long[[values_col]][ok])
  m
}

#' Build a long tibble of genetic correlations (LDSC gencor)
#'
#' The GenoDisc pipeline computes bivariate LDSC between each in-bundle GWAS
#' and a fixed set of external reference traits (the `gencor_gwas_list` in
#' the config). This helper reads each selected bundle GWAS's
#' `gwas_qc$ldsc_gencor_dat$table` and returns the rows in a long tibble
#' keyed on (bundle_gwas, reference_trait).
#'
#' Returns an empty data.table (with the expected columns) when the bundle
#' has no gencor data.
#'
#' @param gd A gd_result opened with gd_open()
#' @param gwas_vec Character vector of selected bundle GWAS names
#' @return data.table with columns: gwas, ref_name, ref_label, rg, rg_se,
#'   rg_p, rg_p_fdr, n_snps, gcov_int, trait_category
build_gencor_long <- function(gd, gwas_vec) {
  empty <- data.table::data.table(
    gwas = character(0),
    ref_name = character(0), ref_label = character(0),
    rg = numeric(0), rg_se = numeric(0),
    rg_p = numeric(0), rg_p_fdr = numeric(0),
    n_snps = integer(0), gcov_int = numeric(0),
    trait_category = character(0),
    reliability = character(0), reliability_note = character(0),
    h2_z_1 = numeric(0), mean_chi2_1 = numeric(0)
  )
  if (length(gwas_vec) == 0) return(empty)

  parts <- lapply(gwas_vec, function(g) {
    d <- safe_access(gd_read(gd, g, "gwas_qc"), "ldsc_gencor_dat")
    tab <- d$table
    if (is.null(tab) || nrow(tab) == 0) return(NULL)
    tab <- as.data.frame(gencor_ensure_reliability(tab, d$logs))
    data.table::data.table(
      gwas          = g,
      ref_name      = as.character(tab$name),
      ref_label     = as.character(tab$label),
      rg            = suppressWarnings(as.numeric(tab$rg)),
      rg_se         = suppressWarnings(as.numeric(tab$rg_se)),
      rg_p          = suppressWarnings(as.numeric(tab$rg_p)),
      rg_p_fdr      = suppressWarnings(as.numeric(tab$rg_p_fdr)),
      n_snps        = suppressWarnings(as.integer(tab$n_snps)),
      gcov_int      = if ("gcov_int" %in% names(tab))
                        suppressWarnings(as.numeric(tab$gcov_int))
                      else NA_real_,
      trait_category = if ("trait_category" %in% names(tab))
                         as.character(tab$trait_category)
                       else NA_character_,
      reliability      = as.character(tab$reliability),
      reliability_note = as.character(tab$reliability_note),
      h2_z_1           = suppressWarnings(as.numeric(tab$h2_z_1)),
      mean_chi2_1      = suppressWarnings(as.numeric(tab$mean_chi2_1))
    )
  })
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0, parts)
  if (length(parts) == 0) return(empty)
  data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
}

#' Build a long tibble of within-primary-list genetic correlations
#'
#' When the pipeline is run with `gencor_within_gwas_list: T`, each primary
#' GWAS gets a `gwas_qc$ldsc_gencor_within_dat$table` whose rows are every
#' OTHER primary in the bundle. Reading all of them yields both directions
#' of each pair (rg(A,B) from A's file and rg(B,A) from B's file). Both are
#' preserved so the heatmap can draw the full N×N matrix without special-
#' casing symmetry; the diagonal is added as rg = 1 (self-correlation).
#'
#' Returns an empty data.table (with the expected columns) when no primary
#' has within-list data (feature was off, or bundle has only one primary).
#'
#' @param gd A gd_result opened with gd_open()
#' @param gwas_vec Character vector of primary GWAS names
#' @return data.table with columns: gwas_row, gwas_col, label_row, label_col,
#'   rg, rg_se, rg_p, rg_p_fdr, n_snps
build_gencor_within_long <- function(gd, gwas_vec) {
  empty <- data.table::data.table(
    gwas_row = character(0), gwas_col = character(0),
    label_row = character(0), label_col = character(0),
    rg = numeric(0), rg_se = numeric(0),
    rg_p = numeric(0), rg_p_fdr = numeric(0),
    n_snps = integer(0),
    reliability = character(0), reliability_note = character(0)
  )
  if (length(gwas_vec) == 0) return(empty)

  # gwas_list gives us the human-readable labels for the diagonal + fallbacks.
  gl <- gd_config(gd)$gwas_list
  label_of <- function(nm) {
    if (!is.null(gl) && "name" %in% names(gl)) {
      lbl <- gl$label[gl$name == nm]
      if (length(lbl) > 0 && !is.na(lbl[1L]) && nzchar(as.character(lbl[1L])))
        return(as.character(lbl[1L]))
    }
    nm
  }

  parts <- lapply(gwas_vec, function(g) {
    d <- safe_access(gd_read(gd, g, "gwas_qc"), "ldsc_gencor_within_dat")
    tab <- d$table
    if (is.null(tab) || nrow(tab) == 0) return(NULL)
    tab <- as.data.frame(gencor_ensure_reliability(tab, d$logs, c("this GWAS", "other GWAS")))
    # label_col resolved via `label_of()` (same source as label_row) so
    # both axes share a label source. The inner per-GWAS `tab$label`
    # column can be all-NA when the bundle's gwas_list carries no user
    # labels — using it directly puts every between-GWAS estimate into
    # a single NA column in the heatmap.
    data.table::data.table(
      gwas_row  = g,
      gwas_col  = as.character(tab$name),
      label_row = label_of(g),
      label_col = vapply(as.character(tab$name), label_of, character(1L)),
      rg        = suppressWarnings(as.numeric(tab$rg)),
      rg_se     = suppressWarnings(as.numeric(tab$rg_se)),
      rg_p      = suppressWarnings(as.numeric(tab$rg_p)),
      rg_p_fdr  = suppressWarnings(as.numeric(tab$rg_p_fdr)),
      n_snps    = suppressWarnings(as.integer(tab$n_snps)),
      reliability      = as.character(tab$reliability),
      reliability_note = as.character(tab$reliability_note)
    )
  })
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0, parts)
  if (length(parts) == 0) return(empty)

  off_diag <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)

  # Diagonal: self-correlation is 1 by construction and lets the heatmap
  # render a clean N×N grid instead of a lattice with gaps.
  in_data <- union(off_diag$gwas_row, off_diag$gwas_col)
  diag_rows <- data.table::data.table(
    gwas_row  = in_data,
    gwas_col  = in_data,
    label_row = vapply(in_data, label_of, character(1L)),
    label_col = vapply(in_data, label_of, character(1L)),
    rg        = 1,
    rg_se     = 0,
    rg_p      = NA_real_,
    rg_p_fdr  = NA_real_,
    n_snps    = NA_integer_
  )
  data.table::rbindlist(list(off_diag, diag_rows), use.names = TRUE, fill = TRUE)
}

#' Heatmap of within-primary-list genetic correlations
#'
#' Takes the long-form data from `build_gencor_within_long()` and renders an
#' N×N tile heatmap keyed on primary-GWAS labels. Fill = rG on a diverging
#' RdBu scale bounded at ±1. Cell text = rG value; FDR-significant off-
#' diagonal cells get a trailing "*". Diagonal shows rG = 1 with no star.
#'
#' Returns NULL when the long-form table is empty (feature off, or single-
#' primary bundle).
#'
#' @param long data.table from build_gencor_within_long()
#' @param font_size numeric, base ggplot font size (axis / legend text)
#' @param cell_font_size numeric, font size for the rG number drawn inside
#'   each cell. Ignored when `show_cell_text = FALSE`.
#' @param show_cell_text logical; if `FALSE`, the per-cell rG number is
#'   omitted (colour + legend only).
#' @param title character, optional plot title
#' @param theme_fn ggplot theme function (e.g. ggplot2::theme_bw)
build_gencor_within_heatmap <- function(long,
                                        font_size = 14,
                                        cell_font_size = 9,
                                        show_cell_text = TRUE,
                                        flip_colours = FALSE,
                                        title = "",
                                        theme_fn = ggplot2::theme_bw) {
  if (is.null(long) || nrow(long) == 0) return(NULL)

  # Preserve the caller's ordering of primaries where possible: use the order
  # of first appearance of each gwas_row in the long form. This tends to be
  # the gwas_list order, which is the users natural mental model.
  ord <- unique(long$label_row)
  long <- data.table::copy(long)
  long[, label_row := factor(label_row, levels = ord)]
  long[, label_col := factor(label_col, levels = ord)]

  # Cell text: two decimals; star for FDR<0.05 off-diagonal cells only.
  long[, cell_text := ifelse(is.na(rg), "",
                              ifelse(is.na(rg_p_fdr) | as.character(gwas_row) == as.character(gwas_col),
                                     sprintf("%.2f", rg),
                                     ifelse(rg_p_fdr < 0.05,
                                            sprintf("%.2f*", rg),
                                            sprintf("%.2f", rg))))]

  # Narrow-white RdBu palette: same ColorBrewer stops as the default
  # divergent palette, but the pale-colour anchors sit at ±0.02 rather
  # than being reached only near ±0.3. That squeezes the near-white
  # band into |rg| < ~0.02, so cells at |rg| = 0.05 already carry
  # visible directional colour, while the mid- and high-magnitude
  # colours still span the full [-1, 1] range as before.
  #
  # Fill limits: symmetric around 0, floored at ±1. If any rg value falls
  # outside [-1, 1] (bivariate LDSC estimates can), the ramp expands
  # symmetrically so the extreme cells still take colour rather than
  # being clipped to grey `na.value`.
  abs_mx <- suppressWarnings(max(abs(long$rg), na.rm = TRUE))
  if (!is.finite(abs_mx) || abs_mx < 1) abs_mx <- 1
  fill_limits <- c(-abs_mx, abs_mx)
  fill_breaks <- if (abs_mx > 1) c(-abs_mx, -0.5, 0, 0.5, abs_mx)
                 else c(-1, -0.5, 0, 0.5, 1)
  # Palette anchors must span the full fill range or scale_fill_gradientn
  # returns na.value (grey) for values outside the anchor range. When the
  # data's |rg| exceeds 1, repeat the palette endpoints at ±abs_mx so the
  # extreme cells still take the deepest blue / red colour.
  anchor_vals <- c(-1, -0.5, -0.15, -0.02, 0, 0.02, 0.15, 0.5, 1)
  anchor_cols <- c("#2166AC", "#4393C3", "#92C5DE", "#D1E5F0",
                    "#FFFFFF",
                    "#FDDBC7", "#F4A582", "#D6604D", "#B2182B")
  # Optional user flip: swap the endpoints so blue ends up on positive rG
  # (default is red = positive rG, matching the ColorBrewer RdBu default).
  if (isTRUE(flip_colours)) anchor_cols <- rev(anchor_cols)
  if (abs_mx > 1) {
    anchor_vals <- c(-abs_mx, anchor_vals, abs_mx)
    anchor_cols <- c(anchor_cols[1L], anchor_cols, anchor_cols[length(anchor_cols)])
  }
  gg <- ggplot2::ggplot(long, ggplot2::aes(x = label_col, y = label_row, fill = rg)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4)
  if (isTRUE(show_cell_text)) {
    gg <- gg + ggplot2::geom_text(ggplot2::aes(label = cell_text),
                                  size = cell_font_size / .pt, colour = "black")
  }
  gg +
    ggplot2::scale_fill_gradientn(
      colours = anchor_cols,
      values  = scales::rescale(anchor_vals, to = c(0, 1), from = fill_limits),
      limits  = fill_limits,
      breaks  = fill_breaks,
      name    = "rG"
    ) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::coord_equal() +
    ggplot2::labs(title = if (nzchar(title)) title else NULL, x = NULL, y = NULL) +
    theme_fn(base_size = font_size) +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_text(angle = 45, hjust = 0),
      panel.grid   = ggplot2::element_blank(),
      legend.position = "right"
    )
}

#' Per-GWAS QC statistics for the GWAS QC → QC Summary table
#'
#' Combines the fields shown in the single-GWAS QC Summary (N variants pre-QC,
#' identified genome build, N variants post-QC, Lambda GC, Max chi², N GWS
#' variants) plus the GWAS label if provided. Powers both single-GWAS mode
#' (one row) and the wide compare-mode table (one column per GWAS).
#'
#' @param gd A gd_result opened with gd_open()
#' @param gwas_vec Character vector of GWAS names
#' Long-form pathway enrichment summary for one primary GWAS
#'
#' Combines the two per-primary pathway tables carried by the bundle
#' (`tx$pathway$magma` and `tx$pathway$twas_gsea`) into a single long-form
#' data.table keyed on (Name, Gmt, Method, Panel). Powers the Pathway
#' Summary heatmap: rows = pathway, columns/facets = Method × Panel × Gmt.
#'
#' MAGMA has no panel dimension so `Panel = "MAGMA"` (a placeholder so a
#' single ggplot faceting scheme can carry both methods). TWAS-GSEA panels
#' are the tidy labels applied by `tidy_panel_names()` inside
#' `read_pathway_twas_gsea()`.
#'
#' Both methods emit `P` and `P.FDR`; MAGMA additionally has a signed
#' `BETA`, TWAS-GSEA has `Estimate` + `Z`. To let one ggplot scale colour
#' both consistently we derive a common `Z_signed` column:
#'   MAGMA:      BETA / SE            (Wald-Z on the beta)
#'   TWAS-GSEA:  Z                    (already emitted by TWAS-GSEA-fast)
#' and an always-positive `neg_log10_fdr` for the alternative fill.
#'
#' Returns an empty data.table (with the expected columns) when neither
#' pathway block is populated for this primary.
#'
#' @param gd A gd_result opened with gd_open()
#' @param gwas Character(1) primary GWAS name
#' @return data.table: gwas, Name, Gmt, Method, Panel, Z_signed,
#'   neg_log10_fdr, P, P.FDR, N_Genes
build_pathway_long <- function(gd, gwas) {
  empty <- data.table::data.table(
    gwas = character(0), Name = character(0), Gmt = character(0),
    Method = character(0), Panel = character(0),
    Z_signed = numeric(0), neg_log10_fdr = numeric(0),
    P = numeric(0), P.FDR = numeric(0), N_Genes = integer(0)
  )

  pathway <- gd_read(gd, gwas, "tx/pathway")
  if (is.null(pathway)) return(empty)

  parts <- list()

  # MAGMA side
  m <- pathway$magma
  if (!is.null(m) && nrow(m) > 0) {
    m <- as.data.frame(m)
    parts[[length(parts) + 1L]] <- data.table::data.table(
      gwas          = gwas,
      Name          = as.character(m$Name),
      Gmt           = as.character(m$Gmt),
      Method        = "MAGMA",
      Panel         = "MAGMA",
      Z_signed      = suppressWarnings(m$BETA / m$SE),
      neg_log10_fdr = -log10(pmax(suppressWarnings(as.numeric(m$P.FDR)), 1e-300)),
      P             = suppressWarnings(as.numeric(m$P)),
      P.FDR         = suppressWarnings(as.numeric(m$P.FDR)),
      N_Genes       = suppressWarnings(as.integer(m$`N Genes`))
    )
  }

  # TWAS-GSEA side (has Panel already)
  t <- pathway$twas_gsea
  if (!is.null(t) && nrow(t) > 0) {
    t <- as.data.frame(t)
    parts[[length(parts) + 1L]] <- data.table::data.table(
      gwas          = gwas,
      Name          = as.character(t$Name),
      Gmt           = as.character(t$Gmt),
      Method        = "TWAS-GSEA (non-dir)",
      Panel         = as.character(t$Panel),
      Z_signed      = suppressWarnings(as.numeric(t$Z)),
      neg_log10_fdr = -log10(pmax(suppressWarnings(as.numeric(t$P.FDR)), 1e-300)),
      P             = suppressWarnings(as.numeric(t$P)),
      P.FDR         = suppressWarnings(as.numeric(t$P.FDR)),
      N_Genes       = suppressWarnings(as.integer(t$N))
    )
  }

  if (length(parts) == 0L) return(empty)
  data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
}

#' Heatmap of the pathway summary long form
#'
#' Mirrors the styling of `build_tx_drug_gtable()` (mod_enrichment.R) for
#' visual consistency with the DrugTargetor Summary heatmap:
#'
#'   shape 15 (solid square)      FDR p < 0.05 overlay, drawn FIRST as a
#'                                black background at point_size + 2 so
#'                                the square's edges show as a black
#'                                halo around the coloured circle in
#'                                front. Solid (not hollow) to match the
#'                                DrugTargetor Drug summary convention.
#'   shape 16 (filled circle)     coloured by Z-score, white->green ramp,
#'                                limits = c(0, max), drawn ON TOP of the
#'                                FDR square so the Z score is visible in
#'                                the middle even for FDR-significant
#'                                cells. Depleted / negative Z values
#'                                fall off the scale as transparent.
#'   shape 21 (hollow circle)     nominal p < 0.05 overlay, drawn LAST at
#'                                point_size + 1 so the ring shows
#'                                around the coloured circle. Hollow
#'                                (fill = NA) so the colour still
#'                                shows through the centre.
#'
#' Rows = pathway (`Name`); x = Panel; facet columns = Method (MAGMA one
#' column, TWAS-GSEA one column per TWAS panel).
#'
#' Assumes the caller has already narrowed to a manageable number of rows
#' (typically ≤ 50). Returns NULL on an empty input.
#'
#' @param long data.table from build_pathway_long()
#' @param sort_choice "significance" (default; by min P.FDR across
#'   methods, most significant on top) or "alphabetical".
#' @param font_size numeric, ggplot base font size.
#' @param point_size numeric, tile "point" size (matches Drug summary).
#' @param theme_fn ggplot theme function.
build_pathway_summary_gtable <- function(long,
                                          sort_choice = "significance",
                                          font_size = 14,
                                          point_size = 5,
                                          theme_fn = ggplot2::theme_bw,
                                          title = "",
                                          panel_h_pt = NULL,
                                          left_pad_pt = 0) {
  if (is.null(long) || nrow(long) == 0) return(NULL)
  long <- data.table::copy(long)

  # Row ordering
  ord <- if (sort_choice == "alphabetical") {
    sort(unique(long$Name), decreasing = TRUE)
  } else {
    agg <- long[, .(min_fdr = suppressWarnings(min(P.FDR, na.rm = TRUE))), by = Name]
    agg[is.infinite(min_fdr), min_fdr := NA_real_]
    # Most significant at top -> reverse so lowest FDR ends up last (top).
    rev(agg[order(min_fdr, na.last = TRUE), Name])
  }
  long[, Name := factor(Name, levels = ord)]

  methods <- c("MAGMA", "TWAS-GSEA (non-dir)")
  methods <- methods[methods %in% long$Method]
  long[, Method := factor(Method, levels = methods)]

  # Both pathway methods behave as non-directional here (MAGMA uses a
  # one-sided competitive gene-set test; TWAS-GSEA non-dir emits a
  # right-tail P). Match the Drug summary's `pos_data` style verbatim:
  # shape 16, colour = Z, white -> green, positive-only limits.
  pos_data <- long[!is.na(Z_signed)]
  mx <- suppressWarnings(max(pos_data$Z_signed, na.rm = TRUE))
  if (!is.finite(mx) || mx <= 0) mx <- 1

  gg <- ggplot2::ggplot(long, ggplot2::aes(x = Panel, y = Name)) +
    ggplot2::geom_blank() +
    theme_fn(base_size = font_size)

  # Layer order matters: FDR square drawn FIRST as the black background
  # (solid, shape 15) so its corners protrude around the coloured circle
  # that goes on top. Then the coloured circle. Nominal hollow ring LAST
  # so it sits on top of the coloured circle showing colour through its
  # transparent centre.

  gg <- gg +
    ggplot2::geom_point(
      data = long[!is.na(P.FDR) & P.FDR < 0.05],
      ggplot2::aes(x = Panel, y = Name),
      colour = "black", size = point_size + 2, shape = 15
    )

  if (nrow(pos_data) > 0) {
    gg <- gg +
      ggplot2::geom_point(
        data = pos_data,
        ggplot2::aes(colour = Z_signed),
        shape = 16, size = point_size
      ) +
      ggplot2::scale_colour_gradientn(
        colours  = c("#FFFFFF", "#00CC66"),
        na.value = "transparent",
        name     = "Enrichment\nZ-score",
        limits   = c(0, mx)
      )
  }

  gg <- gg +
    ggplot2::geom_point(
      data = long[!is.na(P) & P < 0.05],
      ggplot2::aes(x = Panel, y = Name),
      colour = "black", fill = NA, size = point_size + 1, shape = 21
    ) +
    ggplot2::facet_grid(cols = ggplot2::vars(Method),
                        scales = "free_x", space = "free_x") +
    ggplot2::labs(x = NULL, y = NULL,
                  title = if (nzchar(title)) title else NULL) +
    ggplot2::theme(
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1),
      strip.text       = ggplot2::element_text(face = "bold"),
      plot.title       = ggplot2::element_text(hjust = 0.5),
      plot.margin      = ggplot2::margin(t = 5.5, r = 5.5, b = 5.5,
                                          l = left_pad_pt, unit = "pt"),
      panel.grid.minor = ggplot2::element_blank()
    )
  gt <- ggplot2::ggplot_gtable(ggplot2::ggplot_build(gg))
  reserve_legend_space(gt, panel_h_pt)
}

#' Multi-GWAS pathway summary long form
#'
#' Same shape as `build_pathway_long()` but pooled across every primary in
#' `gwas_vec` with a `GWAS` column added. Each primary is bundled with its
#' own pooled-FDR so the reported P.FDR is per-primary (see
#' read_pathway_*() in package_results_functions.R).
#'
#' @param gd A gd_result opened with gd_open()
#' @param gwas_vec Character vector of primary GWAS names
#' @return data.table with the same columns as build_pathway_long() plus
#'   `GWAS`, ordered so `GWAS` is the first column.
build_pathway_long_multi <- function(gd, gwas_vec) {
  empty <- data.table::data.table(
    GWAS = character(0), gwas = character(0),
    Name = character(0), Gmt = character(0),
    Method = character(0), Panel = character(0),
    Z_signed = numeric(0), neg_log10_fdr = numeric(0),
    P = numeric(0), P.FDR = numeric(0), N_Genes = integer(0)
  )
  if (length(gwas_vec) == 0L) return(empty)
  parts <- lapply(gwas_vec, function(g) {
    d <- build_pathway_long(gd, g)
    if (is.null(d) || nrow(d) == 0L) return(NULL)
    d[, GWAS := g]
    d
  })
  parts <- Filter(function(x) !is.null(x) && nrow(x) > 0, parts)
  if (length(parts) == 0L) return(empty)
  out <- data.table::rbindlist(parts, use.names = TRUE, fill = TRUE)
  data.table::setcolorder(out,
    c("GWAS", setdiff(names(out), "GWAS")))
  out
}

#' Multi-GWAS pathway summary heatmap
#'
#' Same shape/colour conventions as `build_pathway_summary_gtable()`; the
#' only structural difference is that the facet-cols dimension is now
#' `GWAS × Method` (one facet per primary × method), so cross-primary
#' patterns are legible side-by-side. Panels stay on the x-axis inside
#' each facet.
#'
#' Returns NULL on empty input.
build_pathway_summary_multi_gtable <- function(long,
                                                sort_choice = "significance",
                                                font_size = 14,
                                                point_size = 5,
                                                theme_fn = ggplot2::theme_bw,
                                                title = "",
                                                panel_h_pt = NULL,
                                                left_pad_pt = 0) {
  if (is.null(long) || nrow(long) == 0) return(NULL)
  long <- data.table::copy(long)

  ord <- if (sort_choice == "alphabetical") {
    sort(unique(long$Name), decreasing = TRUE)
  } else {
    # Rank by the SMALLEST P.FDR seen across any (GWAS, Method, Panel).
    agg <- long[, .(min_fdr = suppressWarnings(min(P.FDR, na.rm = TRUE))), by = Name]
    agg[is.infinite(min_fdr), min_fdr := NA_real_]
    rev(agg[order(min_fdr, na.last = TRUE), Name])
  }
  long[, Name := factor(Name, levels = ord)]

  methods <- c("MAGMA", "TWAS-GSEA (non-dir)")
  methods <- methods[methods %in% long$Method]
  long[, Method := factor(Method, levels = methods)]
  # Preserve caller's GWAS ordering
  long[, GWAS := factor(GWAS, levels = unique(long$GWAS))]

  pos_data <- long[!is.na(Z_signed)]
  mx <- suppressWarnings(max(pos_data$Z_signed, na.rm = TRUE))
  if (!is.finite(mx) || mx <= 0) mx <- 1

  gg <- ggplot2::ggplot(long, ggplot2::aes(x = Panel, y = Name)) +
    ggplot2::geom_blank() +
    theme_fn(base_size = font_size)

  # Same layer order as the single-GWAS gtable: FDR solid square as
  # background, coloured circle on top, nominal hollow ring last.
  gg <- gg +
    ggplot2::geom_point(
      data = long[!is.na(P.FDR) & P.FDR < 0.05],
      ggplot2::aes(x = Panel, y = Name),
      colour = "black", size = point_size + 2, shape = 15
    )

  if (nrow(pos_data) > 0) {
    gg <- gg +
      ggplot2::geom_point(
        data = pos_data,
        ggplot2::aes(colour = Z_signed),
        shape = 16, size = point_size
      ) +
      ggplot2::scale_colour_gradientn(
        colours  = c("#FFFFFF", "#00CC66"),
        na.value = "transparent",
        name     = "Enrichment\nZ-score",
        limits   = c(0, mx)
      )
  }

  gg <- gg +
    ggplot2::geom_point(
      data = long[!is.na(P) & P < 0.05],
      ggplot2::aes(x = Panel, y = Name),
      colour = "black", fill = NA, size = point_size + 1, shape = 21
    ) +
    ggplot2::facet_grid(cols = ggplot2::vars(GWAS, Method),
                        scales = "free_x", space = "free_x") +
    ggplot2::labs(x = NULL, y = NULL,
                  title = if (nzchar(title)) title else NULL) +
    ggplot2::theme(
      axis.text.x      = ggplot2::element_text(angle = 45, hjust = 1),
      strip.text       = ggplot2::element_text(face = "bold"),
      plot.title       = ggplot2::element_text(hjust = 0.5),
      plot.margin      = ggplot2::margin(t = 5.5, r = 5.5, b = 5.5,
                                          l = left_pad_pt, unit = "pt"),
      panel.grid.minor = ggplot2::element_blank()
    )
  gt <- ggplot2::ggplot_gtable(ggplot2::ggplot_build(gg))
  reserve_legend_space(gt, panel_h_pt)
}

#' @param gwas_list Optional data.frame from gd_config(gd)$gwas_list (uses
#'   `name` / `label` columns to supply human-readable labels).
#' @return data.table with columns: gwas, label, n_var_orig, build,
#'   n_snp_final, lambda_gc, max_chi2, n_sig_snp
build_qc_summary_long <- function(gd, gwas_vec, gwas_list = NULL) {
  if (length(gwas_vec) == 0) {
    return(data.table::data.table(
      gwas = character(0), label = character(0), population = character(0),
      n_var_orig = integer(0), build = character(0),
      n_snp_final = integer(0),
      lambda_gc = numeric(0), max_chi2 = numeric(0),
      n_sig_snp = integer(0),
      int_est = numeric(0), int_se = numeric(0),
      strand = character(0)
    ))
  }
  rows <- lapply(gwas_vec, function(g) {
    q <- gd_read(gd, g, "gwas_qc")
    cv <- safe_access(q, "cleaner_dat", "val")
    lv <- safe_access(q, "ldsc_dat", "val")
    build_val <- if (!is.null(cv$build$build)) as.character(cv$build$build)
                 else NA_character_
    if (is.null(build_val) || length(build_val) == 0 || is.na(build_val))
      build_val <- "Unknown"
    label <- if (!is.null(gwas_list) && "name" %in% names(gwas_list)) {
      lbl <- gwas_list$label[gwas_list$name == g]
      if (length(lbl) == 0 || is.na(lbl[1L])) g else as.character(lbl[1L])
    } else g
    population <- if (!is.null(gwas_list) &&
                      all(c("name", "population") %in% names(gwas_list))) {
      pop <- gwas_list$population[gwas_list$name == g]
      if (length(pop) == 0 || is.na(pop[1L])) NA_character_ else as.character(pop[1L])
    } else NA_character_
    data.table::data.table(
      gwas        = g,
      label       = label,
      population  = population,
      n_var_orig  = suppressWarnings(as.integer(cv$n_var_orig)),
      build       = build_val,
      n_snp_final = suppressWarnings(as.integer(cv$n_snp_final)),
      lambda_gc   = gd_qc_stat(q, "lambda_gc"),
      max_chi2    = gd_qc_stat(q, "max_chi2"),
      n_sig_snp   = suppressWarnings(as.integer(gd_qc_stat(q, "n_sig_snp"))),
      int_est     = if (!is.null(lv$int_est)) as.numeric(lv$int_est) else NA_real_,
      int_se      = if (!is.null(lv$int_se))  as.numeric(lv$int_se)  else NA_real_,
      strand      = format_strand_check(cv$strand_check)
    )
  })
  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

#' One-line summary of strand-ambiguous (A/T, C/G) variant handling for the QC
#' table, from gwas_qc$cleaner_dat$val$strand_check (NULL for bundles made before
#' it existed -> NA, and the row is dropped).
format_strand_check <- function(sc) {
  if (is.null(sc) || is.null(sc$call) || is.null(sc$n_ambig_cleaned)) return(NA_character_)
  fmt_n <- function(x) formatC(as.integer(x), format = "d", big.mark = ",")
  frac <- if (!is.null(sc$frac) && !is.na(sc$frac)) sprintf(" (%.2f%% flipped)", 100 * as.numeric(sc$frac)) else ""
  call <- switch(as.character(sc$call),
    forward = "Reference strand", reverse = "Opposite strand",
    inconsistent = if (identical(sc$freq_resolution, "used")) "Inconsistent - resolved by allele frequency"
                   else "Inconsistent - not resolvable",
    "Not assessed")
  n_fm <- if (is.null(sc$n_ambig_in_finemap)) 0 else sc$n_ambig_in_finemap
  paste0(call, frac, "; ", fmt_n(sc$n_ambig_cleaned), " A/T, C/G variants, ",
         fmt_n(n_fm), " eligible for COJO/fine-mapping")
}

#' Per-GWAS LDSC SNP-heritability + LDSC intercept for the SNP-h² tab
#'
#' Reads `gwas_qc$ldsc_dat$val` for each GWAS and returns a one-row-per-GWAS
#' data.table. Missing values (LDSC not run, block absent) become NA and the
#' UI renders them as em-dashes.
#'
#' @param gd A gd_result opened with gd_open()
#' @param gwas_vec Character vector of GWAS names
#' @return data.table with columns: gwas, h2, h2_se, int_est, int_se
build_heritability_long <- function(gd, gwas_vec) {
  if (length(gwas_vec) == 0) {
    return(data.table::data.table(
      gwas = character(0),
      h2 = numeric(0), h2_se = numeric(0),
      int_est = numeric(0), int_se = numeric(0)
    ))
  }
  rows <- lapply(gwas_vec, function(g) {
    v <- safe_access(gd_read(gd, g, "gwas_qc"), "ldsc_dat", "val")
    data.table::data.table(
      gwas    = g,
      h2      = if (!is.null(v$obs_h2_est)) as.numeric(v$obs_h2_est) else NA_real_,
      h2_se   = if (!is.null(v$obs_h2_se)) as.numeric(v$obs_h2_se) else NA_real_,
      int_est = if (!is.null(v$int_est))   as.numeric(v$int_est)   else NA_real_,
      int_se  = if (!is.null(v$int_se))    as.numeric(v$int_se)    else NA_real_
    )
  })
  data.table::rbindlist(rows, use.names = TRUE, fill = TRUE)
}

#' Observed-to-liability scale conversion factor for SNP-h² (Lee et al. 2011)
#'
#' h2_liab = h2_obs * K^2 (1-K)^2 / (P (1-P) z^2), z = dnorm(qnorm(1-K)).
#' The same factor as LDSC's --samp-prev/--pop-prev; SEs / SDs scale by it too.
#'
#' @param K population prevalence (vector)
#' @param P sample prevalence (proportion of cases; 0.5 for effective-N sumstats)
#' @return numeric vector; NA where K or P is missing or outside (0, 1)
liability_factor <- function(K, P) {
  K <- suppressWarnings(as.numeric(K))
  P <- suppressWarnings(as.numeric(P))
  ok <- !is.na(K) & !is.na(P) & K > 0 & K < 1 & P > 0 & P < 1
  out <- rep(NA_real_, length(ok))
  z <- stats::dnorm(stats::qnorm(1 - K[ok]))
  out[ok] <- K[ok]^2 * (1 - K[ok])^2 / (P[ok] * (1 - P[ok]) * z^2)
  out
}

#' Order the selected GWAS for display
#'
#' Applied to the column order of comparison matrices. Requires the QC table
#' from build_overview_qc() when ordering by N / lambda / h2 / n_sig_snp.
#'
#' @param gwas_vec character vector as returned by selected_gwas_multi()
#' @param mode one of "as_selected", "alphabetical", "n", "n_sig_snp", "h2"
#' @param qc optional data.table from build_overview_qc(); required for
#'   metric-based modes
order_gwas <- function(gwas_vec, mode = "as_selected", qc = NULL) {
  if (length(gwas_vec) <= 1L) return(gwas_vec)
  mode <- if (is.null(mode)) "as_selected" else as.character(mode)
  if (mode == "alphabetical") return(sort(gwas_vec))
  metric_col <- switch(mode,
    n           = "N",
    n_sig_snp   = "n_sig_snp",
    h2          = "h2",
    NA_character_
  )
  if (!is.na(metric_col) && !is.null(qc) && metric_col %in% names(qc)) {
    q <- qc[gwas %in% gwas_vec]
    v <- suppressWarnings(as.numeric(q[[metric_col]]))
    ord <- order(-v, q$gwas, na.last = TRUE)
    return(as.character(q$gwas[ord]))
  }
  gwas_vec
}

#' Apply the shared comparison-mode filters
#'
#' Filter order (each step preserves the "column present but empty" invariant
#' downstream since we never drop GWAS from the reference vector):
#'   1. panel restriction (if `cf$panel` is a non-empty character)
#'   2. evidence-required (if `cf$evidence_required` is TRUE, drop rows where
#'      evidence is FALSE / NA)
#'   3. significance threshold on the chosen basis (drop rows above threshold)
#'   4. "significant in >= k GWAS" (drop entities failing the recurrence test)
#'
#' @param long data.table from build_comparison_long()
#' @param cf named list with:
#'   sig_basis ("fdr" | "p"), sig_threshold (numeric),
#'   evidence_required (logical), panel (character or NULL/""), k_min (integer)
#' @return filtered data.table (still in long form)
apply_comparison_filters <- function(long, cf = list()) {
  if (nrow(long) == 0) return(long)
  dt <- data.table::copy(long)

  panel_pick <- cf$panel
  if (!is.null(panel_pick) && length(panel_pick) > 0 && nzchar(panel_pick[1L])) {
    dt <- dt[is.na(panel) | panel %in% panel_pick]
  }

  if (isTRUE(cf$evidence_required)) {
    dt <- dt[!is.na(evidence) & evidence == TRUE]
  }

  basis <- if (identical(cf$sig_basis, "p")) "p" else "fdr"
  thr <- if (!is.null(cf$sig_threshold)) as.numeric(cf$sig_threshold) else 0.05

  # Recurrence filter: keep entities significant in >= k_min GWAS on the basis.
  # k_min = 1 means "at least one GWAS", which drops entities that are not
  # significant anywhere. Only skip the filter when k_min is not provided or
  # is explicitly < 1.
  k_min <- if (!is.null(cf$k_min)) as.integer(cf$k_min) else 1L
  if (!is.na(k_min) && k_min >= 1L) {
    dt[, .gd_sig := !is.na(.SD[[1L]]) & .SD[[1L]] < thr, .SDcols = basis]
    counts <- dt[, .(k = sum(.gd_sig)), by = entity_id]
    keep_ids <- counts[k >= k_min, entity_id]
    dt <- dt[entity_id %in% keep_ids]
    dt[, .gd_sig := NULL]
  }

  dt
}
