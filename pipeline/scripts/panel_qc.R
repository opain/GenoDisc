#!/usr/bin/Rscript
# Standard QC report for a GenoDisc molecular-QTL panel, generated at ingestion.
# Writes {panel_dir}/{panel}.qc.json so the manifest/UI can show panel coverage.
#
# Metrics (FUSION panels):
#   n_features        - models in the final .pos (FUSION only keeps features whose
#                       cis model built; GenoDisc applies NO extra cis-h2 filter, so
#                       n_pass_model == n_features).
#   n_weight_files    - .wgt.RDat files present under {panel}/ (should == n_features)
#   snp_overlap       - fraction of a sample of the panel's weight SNPs present in
#                       the GenoDisc LD reference for the panel's ancestry (the
#                       metric that catches a build/rsID mismatch). NA if the ref
#                       isn't available at QC time.
#   id_type_conformance - fraction of ids matching the declared id_type
#   build, ancestry, feature_type, declared_n - echoed from the registry
suppressMessages({library(optparse); library(data.table); library(jsonlite)})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--panel_dir", type = "character"),
  make_option("--panel",     type = "character"),
  make_option("--ancestry",  type = "character", default = NA),
  make_option("--feature_type", type = "character", default = NA),
  make_option("--id_type",   type = "character", default = NA),
  make_option("--genome_build", type = "character", default = NA),
  make_option("--declared_n", type = "integer",   default = NA),
  make_option("--ld_ref_prefix", type = "character", default = NA,
              help = "LD ref prefix; QC appends <chr>.bim (e.g. .../1KG.Phase3.AFR.MAF_001.fusion.chr)"),
  make_option("--max_wgt",   type = "integer", default = 40L,
              help = "sample this many weight files for SNP overlap")
)))

pos_path <- file.path(opt$panel_dir, paste0(opt$panel, ".pos"))
if (!file.exists(pos_path)) stop("panel_qc: .pos not found: ", pos_path)
pos <- fread(pos_path)
wdir <- file.path(opt$panel_dir, opt$panel)
wfiles <- list.files(wdir, pattern = "\\.wgt\\.RDat$", full.names = TRUE)

# --- id-type conformance ---
id_ok <- NA_real_
if (!is.na(opt$id_type)) {
  pat <- switch(opt$id_type,
                ensembl_gene         = "^ENSG[0-9]+",
                HERV_family_cytoband = "_[0-9XY]+[pq][0-9]",
                hgnc_symbol          = "^[A-Za-z]",
                uniprot              = "^[A-Z0-9]+",
                NA_character_)
  if (!is.na(pat)) id_ok <- mean(grepl(pat, pos$ID))
}

# --- build / position sanity ---
chr_ok <- mean(pos$CHR %in% c(1:22, "X", "Y", 23, 24))
pos_ok <- mean(as.numeric(pos$P0) <= as.numeric(pos$P1), na.rm = TRUE)

# --- SNP overlap vs the panel-ancestry LD reference ---
snp_overlap <- NA_real_; n_snp_checked <- 0L
if (!is.na(opt$ld_ref_prefix) && length(wfiles) > 0L) {
  samp <- wfiles[seq_len(min(length(wfiles), opt$max_wgt))]
  wsnps <- list()
  for (f in samp) {
    e <- new.env()
    ok <- tryCatch({ load(f, envir = e); TRUE }, error = function(err) FALSE)
    if (ok && !is.null(e$snps)) wsnps[[f]] <- data.frame(chr = e$snps[, 1], rsid = e$snps[, 2],
                                                         stringsAsFactors = FALSE)
  }
  if (length(wsnps)) {
    ws <- unique(do.call(rbind, wsnps))
    chrs <- unique(ws$chr)
    refsnps <- character(0)
    for (ch in chrs) {
      bim <- paste0(opt$ld_ref_prefix, ch, ".bim")
      if (file.exists(bim)) refsnps <- c(refsnps, fread(bim, header = FALSE)[[2]])
    }
    if (length(refsnps)) {
      n_snp_checked <- nrow(ws)
      snp_overlap <- mean(ws$rsid %in% refsnps)
    }
  }
}

qc <- list(
  panel = opt$panel,
  ancestry = opt$ancestry,
  feature_type = opt$feature_type,
  id_type = opt$id_type,
  genome_build = opt$genome_build,
  declared_n = opt$declared_n,
  n_features = nrow(pos),
  n_pass_model = nrow(pos),         # FUSION self-filters; no extra GenoDisc h2 gate
  n_weight_files = length(wfiles),
  weight_files_match_features = length(wfiles) == nrow(pos),
  id_type_conformance = round(id_ok, 4),
  chr_valid_frac = round(chr_ok, 4),
  pos_order_valid_frac = round(pos_ok, 4),
  snp_overlap_ld_ref = if (is.na(snp_overlap)) NA else round(snp_overlap, 4),
  snp_overlap_n_checked = n_snp_checked,
  generated_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC")
)
out <- file.path(opt$panel_dir, paste0(opt$panel, ".qc.json"))
write_json(qc, out, auto_unbox = TRUE, pretty = TRUE, na = "null")
cat("panel_qc: wrote", out, "- n_features", qc$n_features,
    "| snp_overlap", ifelse(is.na(snp_overlap), "NA", round(snp_overlap, 3)), "\n")
