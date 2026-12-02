#!/usr/bin/Rscript
# FUSION format adapter for the GenoDisc panel-ingestion framework.
#
# Turns an extracted FUSION weights archive into a canonical GenoDisc panel:
#   {panel_dir}/{panel}/*.wgt.RDat   (the weight files)
#   {panel_dir}/{panel}.pos          (header: PANEL WGT ID CHR P0 P1 N)
# with WGT = "<panel>/<file>" so both FUSION.assoc_test (--weights_dir
# <panel_dir>) and FeaturePred.V2.0.R (reads <weights_dir>/<PANEL>/<file>)
# resolve the weights (same contract as prep_herv.R / prep_fetal_brain.R).
#
# It is the reusable generalisation of scripts/prep_herv.R. The adapter is the
# single extension point for FUSION-format panels: a new FUSION panel needs a
# registry entry (source + optional split), NOT a bespoke script. Later adapters
# (e.g. PredictDB -> FUSION, eQTL/pQTL sumstats -> SMR BESD) live beside this one
# under scripts/adapters/ and present the same CLI contract:
#   --panel_dir <dir with the extracted archive>  --panel <registry id>
#   --n <sample_size>  --feature_type <gene|HERV|protein|splice|all>
#   --id_type <ensembl_gene|hgnc_symbol|HERV_family_cytoband|...>
#
# Declarative split (registry `split.filter.feature_type`):
#   HERV  -> keep only HERV features (FAMILY_cytoband ids, e.g. ERVLE_1p36.32a)
#   gene  -> keep only non-HERV (protein-coding gene) features
#   all/"" -> keep everything
# One source archive + two registry entries (feature_type HERV and gene) =
# two independently selectable panels, no per-dataset code.
suppressMessages(library(optparse)); suppressMessages(library(data.table))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--panel_dir", type = "character"),
  make_option("--panel",     type = "character"),
  make_option("--n",         type = "integer"),
  make_option("--feature_type", type = "character", default = "all"),
  make_option("--id_type",   type = "character", default = "ensembl_gene"),
  make_option("--resdir",    type = "character", default = NA,
              help = "needed only for id_type=hgnc_symbol (biomart remap)")
)))
pd <- opt$panel_dir
out_pos <- file.path(pd, paste0(opt$panel, ".pos"))
HERV_RE <- "_[0-9XY]+[pq][0-9]"   # FAMILY_cytoband, e.g. ERVLE_1p36.32a

# 1. Pick the plain .pos (header exactly "WGT ID CHR P0 P1"), not a variant whose
#    DIR column hard-codes an absolute author path.
cands <- list.files(pd, pattern = "\\.pos$", recursive = TRUE, full.names = TRUE)
cands <- cands[basename(cands) != basename(out_pos)]
pick <- NULL
for (f in cands) {
  h <- strsplit(trimws(readLines(f, 1)), "[ \t]+")[[1]]
  if (identical(h, c("WGT", "ID", "CHR", "P0", "P1"))) { pick <- f; break }
}
if (is.null(pick)) stop("fusion_adapter: no plain 'WGT ID CHR P0 P1' .pos under ", pd)
pos <- fread(pick)

# 2. Locate the weight-file directory by finding the first WGT basename on disk,
#    then move it to <panel_dir>/<panel>/ and rewrite WGT = "<panel>/<file>".
first <- basename(pos$WGT[1])
hits <- list.files(pd, pattern = paste0("^", gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", first), "$"),
                   recursive = TRUE, full.names = TRUE)
if (length(hits) == 0L) stop("fusion_adapter: weight file not found for ", first)
src_wdir  <- dirname(hits[1])
dest_wdir <- file.path(pd, opt$panel)
if (normalizePath(src_wdir) != normalizePath(dest_wdir, mustWork = FALSE)) {
  if (dir.exists(dest_wdir)) unlink(dest_wdir, recursive = TRUE)
  if (!file.rename(src_wdir, dest_wdir)) stop("fusion_adapter: failed to move ", src_wdir)
}

# 3. Declarative feature-type split.
ft <- tolower(opt$feature_type)
is_herv <- grepl(HERV_RE, pos$ID)
if (ft == "herv") {
  keep <- is_herv
} else if (ft == "gene") {
  keep <- !is_herv
} else {
  keep <- rep(TRUE, nrow(pos))
}
cat("fusion_adapter: feature_type=", opt$feature_type, " keep ", sum(keep), " of ",
    nrow(pos), " features\n", sep = "")
if (sum(keep) == 0L) stop("fusion_adapter: split kept 0 features (feature_type=", opt$feature_type, ")")
pos <- pos[keep]
pos[, WGT := file.path(opt$panel, basename(WGT))]
if (!file.exists(file.path(pd, pos$WGT[1])))
  stop("fusion_adapter: WGT path does not resolve under panel_dir: ", file.path(pd, pos$WGT[1]))

# 4. Optional HGNC-symbol -> Ensembl-id harmonisation (mirrors insert_n_nongtex.R)
#    so gene panels keyed by symbol match the gene-based downstream.
if (identical(opt$id_type, "hgnc_symbol")) {
  if (is.na(opt$resdir)) stop("fusion_adapter: id_type=hgnc_symbol needs --resdir for biomart")
  bm <- read.delim(file.path(opt$resdir, "data/biomart/biomart_genes_grch37.tsv"),
                   stringsAsFactors = FALSE)
  g <- bm[, c("ensembl_gene_id", "external_gene_name", "external_synonym")]
  m1 <- merge(pos, g[, c("ensembl_gene_id", "external_gene_name")],
              by.x = "ID", by.y = "external_gene_name")
  m2 <- merge(pos, g[, c("ensembl_gene_id", "external_synonym")],
              by.x = "ID", by.y = "external_synonym")
  pos <- rbind(m1, m2); pos <- pos[!duplicated(pos$WGT), ]
  pos[, ID := ensembl_gene_id][, ensembl_gene_id := NULL]
  cat("fusion_adapter: remapped", nrow(pos), "HGNC symbols to Ensembl ids\n")
}

# 5. Drop weight files for dropped features; write canonical .pos.
keep_bn <- basename(pos$WGT)
all_w <- list.files(dest_wdir, pattern = "\\.wgt\\.RDat$", full.names = TRUE)
unlink(all_w[!(basename(all_w) %in% keep_bn)])

pos[, PANEL := opt$panel]
pos[, N := opt$n]
out <- pos[, .(PANEL, WGT, ID, CHR, P0, P1, N)]
fwrite(out, out_pos, sep = " ", quote = FALSE)

# 6. Tidy any now-empty nested extraction tree (author archives nest under users/).
if (dir.exists(file.path(pd, "users"))) unlink(file.path(pd, "users"), recursive = TRUE)
cat("fusion_adapter: wrote", nrow(out), "features (N=", opt$n, ") to", out_pos, "\n")
