#!/usr/bin/env Rscript
# Import pre-munged LDSC sumstats (plain munge_sumstats.py output: SNP A1 A2 Z N,
# every w_hm3 SNP listed, blanks where missing) into the reference GWAS panel.
#
# Usage:
#   Rscript import_premunged.R <manifest.tsv> <source_dir> [--dry-run]
#
# manifest.tsv: one row per GWAS (see imported/*/manifest.tsv). The file read is
#   <source_dir>/<src_trait>/<src_trait>.sumstats.gz
#
# For each row it:
#   1. drops SNPs with a missing Z (munge lists all w_hm3 SNPs);
#   2. adds CHR/BP (GRCh37) from the 1000G reference used by the rebuild; SNPs with
#      no position are dropped, and the import aborts if that is more than 1%;
#   3. writes <SGWAS>/<code>.sumstats.gz as CHR SNP BP A1 A2 Z N (the house
#      format, validated with validate_sumstats());
#   4. copies the munge log and COMPLETED.json to <SGWAS>/provenance/<code>/
#      (on the resource store only: they carry the contributor's cluster paths);
#   5. upserts the catalogue row (source = imported:<set>) and sets retired = T,
#      replaced_by = <code> on the codes it replaces.
# Then it writes the committed catalogue and publishes it to the live dir.
# It never deletes a file.
suppressMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
self <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(self)), "catalog_lib.R"))

dry_run <- "--dry-run" %in% args
args <- setdiff(args, "--dry-run")
stopifnot(length(args) == 2L)
manifest_path <- normalizePath(args[1])
src_dir <- normalizePath(args[2])
set_name <- basename(dirname(manifest_path))
MAX_POS_LOSS <- 0.01

man <- fread(manifest_path, sep = "\t", colClasses = "character", encoding = "UTF-8")
cat_dt <- read_catalog()

# New codes must be distinguishable from the original (XXXXNN) database codes.
legacy_pat <- "^[A-Z]{4}[0-9]{2}F?$"
bad <- man[grepl(legacy_pat, code) | !grepl("^[A-Za-z0-9_]+$", code), code]
if (length(bad)) stop("codes must not look like legacy XXXXNN codes and must be [A-Za-z0-9_]: ",
                      paste(bad, collapse = ", "))
if (anyDuplicated(man$code)) stop("duplicate codes in manifest")
clash <- intersect(man$code, cat_dt[!startsWith(source, "imported:"), code])
if (length(clash)) stop("codes already used by the rebuild panel: ", paste(clash, collapse = ", "))
unknown_rep <- setdiff(setdiff(man$replaces, ""), cat_dt$code)
if (length(unknown_rep)) stop("replaces unknown codes: ", paste(unknown_rep, collapse = ", "))

whm3_set <- fread(WHM3, select = "SNP")$SNP
# Positions from the 1000G reference the GenoUtils cleaner uses for the rebuild
# panel (munge_one.sh --ref_chr), so imported files match its coordinates.
ref_chr <- file.path(GD_ROOT, "pipeline_resources/data/1kg/1KG.Phase3.MAF_001.chr")
pos <- rbindlist(lapply(1:22, function(chr) {
  x <- readRDS(paste0(ref_chr, chr, ".rds"))
  x[SNP %in% whm3_set, .(CHR = as.integer(CHR), SNP, BP = as.integer(BP_GRCh37))]
}))
pos <- unique(pos, by = "SNP")
cat(sprintf("position map: %d SNPs (%d of %d w_hm3)\n",
            nrow(pos), sum(whm3_set %in% pos$SNP), length(whm3_set)))

report <- list()
for (i in seq_len(nrow(man))) {
  r <- man[i]
  f <- file.path(src_dir, r$src_trait, paste0(r$src_trait, ".sumstats.gz"))
  d <- fread(f, sep = "\t", colClasses = list(character = c("SNP", "A1", "A2")),
             na.strings = c("", "NA"))
  stopifnot(identical(names(d), c("SNP", "A1", "A2", "Z", "N")))
  n_listed <- nrow(d)
  d <- d[!is.na(Z) & !is.na(N)]
  n_nonmiss <- nrow(d)
  d <- merge(d, pos, by = "SNP")
  n_lost <- n_nonmiss - nrow(d)
  if (n_lost / n_nonmiss > MAX_POS_LOSS) {
    stop(sprintf("%s: %d of %d SNPs have no position (> %.0f%%)",
                 r$code, n_lost, n_nonmiss, 100 * MAX_POS_LOSS))
  }
  setorder(d, CHR, BP)
  d <- d[, ..EXPECTED_HDR]
  n_med <- as.numeric(median(d$N))
  n_max <- as.numeric(max(d$N))
  rep_row <- data.table(code = r$code, src_trait = r$src_trait, listed = n_listed,
                        nonmissing = n_nonmiss, no_position = n_lost, written = nrow(d),
                        median_N = round(n_med), max_N = round(n_max), status = "dry-run")
  if (!dry_run) {
    out <- file.path(SGWAS, paste0(r$code, ".sumstats.gz"))
    tmp <- paste0(out, ".tmp.gz")
    fwrite(d, tmp, sep = "\t")
    v <- validate_sumstats(tmp, whm3_set)
    if (v$status != "shipped") { file.remove(tmp); stop(r$code, ": ", v$note) }
    stopifnot(file.rename(tmp, out))
    prov <- file.path(SGWAS, "provenance", r$code)
    dir.create(prov, recursive = TRUE, showWarnings = FALSE)
    for (pf in c(paste0(r$src_trait, ".log"), "COMPLETED.json")) {
      p <- file.path(src_dir, r$src_trait, pf)
      if (file.exists(p)) file.copy(p, prov, overwrite = TRUE)
    }
    rep_row$status <- "imported"
  }
  report[[i]] <- rep_row
  cat(sprintf("%-22s nonmissing %8d  no-position %5d  written %8d  median N %8.0f\n",
              r$code, n_nonmiss, n_lost, nrow(d), n_med))

  # Catalogue row. N shown is the largest per-SNP N LDSC uses: effective N for
  # binary traits (n_type), total N for quantitative ones.
  row <- data.table(
    code = r$code, category = r$category, trait_label = r$trait_label,
    short_label = r$short_label, ancestry = r$ancestry, phenotype_type = r$phenotype_type,
    n_cases = r$n_cases, n_controls = r$n_controls,
    sample_size_discovery = format(round(n_max), scientific = FALSE, trim = TRUE),
    n_type = if (r$phenotype_type == "disorder") "effective" else "total",
    first_author = r$first_author, year = r$year, pmid = r$pmid, doi = r$doi, url = r$url,
    source = paste0("imported:", set_name), retired = "", replaced_by = "",
    licence = r$licence, conditions = r$conditions,
    permission_status = "pending", permission_note = "")
  keep_cols <- c("permission_status", "permission_note")
  if (r$code %in% cat_dt$code) {  # re-import: keep any permission notes already recorded
    for (k in keep_cols) {
      old <- cat_dt[code == r$code][[k]]
      if (nzchar(old)) set(row, j = k, value = old)
    }
    cat_dt <- cat_dt[code != r$code]
  }
  cat_dt <- rbind(cat_dt, row, fill = TRUE)
  if (nzchar(r$replaces)) cat_dt[code == r$replaces, `:=`(retired = "T", replaced_by = r$code)]
}

report <- rbindlist(report)
fwrite(report, file.path(dirname(manifest_path), "import_report.tsv"), sep = "\t")
if (dry_run) {
  cat("dry run: nothing written\n")
} else {
  write_catalog(cat_dt)
  publish_catalog()
  cat(sprintf("imported %d codes; retired %d\n", nrow(report), sum(nzchar(man$replaces))))
}
