#!/usr/bin/env Rscript
# Combine per-chromosome FUSION outputs of the internal MIMOSA MWAS
# (rules/mwas.smk) into one per-GWAS table, with Bonferroni and BH FDR
# computed within MWAS only, plus a per-CpG drop list and a reason summary.
# Every CpG model for the analysed chromosomes is accounted for: tested,
# dropped at weight prep, or skipped by FUSION (reason parsed from its log).

suppressMessages(library(data.table))
suppressMessages(library(optparse))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--res", type = "character", help = "Comma-separated per-chr FUSION outputs"),
  make_option("--logs", type = "character", help = "Comma-separated per-chr FUSION logs (same order)"),
  make_option("--pos", type = "character", help = "MIMOSA .pos file"),
  make_option("--models", type = "character", help = "MIMOSA .models.tsv"),
  make_option("--prep_dropped", type = "character", help = "MIMOSA .dropped.tsv"),
  make_option("--chr", type = "character", help = "Comma-separated chromosomes analysed"),
  make_option("--out", type = "character", help = "Output prefix")
)))

res_files <- strsplit(opt$res, ",")[[1]]
log_files <- strsplit(opt$logs, ",")[[1]]
chrs <- strsplit(opt$chr, ",")[[1]]
stopifnot(length(res_files) == length(log_files), length(res_files) == length(chrs))

read_fusion <- function(f) {
  out <- list(fread(f, colClasses = list(character = "ID")))
  if (file.exists(paste0(f, ".MHC"))) {   # FUSION writes chr6 26-34 Mb to a separate file
    m <- fread(paste0(f, ".MHC"), colClasses = list(character = "ID"))
    m[, MHC := TRUE]
    out <- c(out, list(m))
  }
  rbindlist(out, fill = TRUE)
}
fus <- rbindlist(lapply(res_files, read_fusion), fill = TRUE)
if (!"MHC" %in% names(fus)) fus[, MHC := FALSE]
fus[is.na(MHC), MHC := FALSE]
fus <- fus[!is.na(ID) & ID != ""]

pos <- fread(opt$pos, colClasses = list(character = c("ID", "CHR")))[CHR %in% chrs]
models <- fread(opt$models, colClasses = list(character = c("CpG", "CHR")))
prep_drop <- fread(opt$prep_dropped, colClasses = list(character = c("CpG", "CHR")))[CHR %in% chrs]

# --- run-time (FUSION) skips: reason from the WARNING line naming the CpG ---
patterns <- c(
  "had no overlapping SNPs" = "no_weight_snps_in_ld_ref",
  "none with non-zero expression weights" = "no_nonzero_weight_snps_in_ld_ref",
  "had no overlapping GWAS Z-scores" = "no_weight_snps_in_gwas",
  "non-overlapping GWAS Z-scores, skipping" = "over_50pct_weight_snps_missing_in_gwas",
  "could not be imputed" = "gwas_z_imputation_failed",
  "mean GWAS Z-score imputation r2" = "gwas_z_imputation_r2_lt_0.7",
  "had zero predictive accuracy" = "zero_predicted_variance",
  "did not have a predictive model" = "no_model")
warn <- unlist(lapply(log_files, function(f) grep("^WARNING", readLines(f), value = TRUE)))
warn_id <- vapply(strsplit(sub("^WARNING :\\s+", "", warn), "\\s+"), `[`, character(1), 3)  # PANEL WGT ID ...
warn_reason <- rep(NA_character_, length(warn))
for (p in names(patterns)) warn_reason[is.na(warn_reason) & grepl(p, warn, fixed = TRUE)] <- patterns[[p]]
if (any(is.na(warn_reason))) stop("unrecognised FUSION warning(s):\n", paste(warn[is.na(warn_reason)], collapse = "\n"))
warn_dt <- unique(data.table(CpG = warn_id, reason = warn_reason), by = "CpG")

tested <- fus[!is.na(TWAS.Z)]
skipped_ids <- setdiff(pos$ID, tested$ID)
run_drop <- merge(data.table(CpG = skipped_ids), warn_dt, by = "CpG", all.x = TRUE)
if (any(is.na(run_drop$reason))) stop("CpG(s) neither tested nor explained by a FUSION warning: ",
                                      paste(head(run_drop[is.na(reason), CpG]), collapse = ", "))
extra <- setdiff(tested$ID, pos$ID)
if (length(extra)) stop("FUSION output contains CpGs not in the .pos file: ", paste(head(extra), collapse = ", "))

# --- results table ---
out <- merge(tested[, .(CpG = ID, MWAS_Z = as.numeric(TWAS.Z), MWAS_P = as.numeric(TWAS.P),
                        NSNP = as.integer(NSNP), NWGT = as.integer(NWGT), MHC)],
             models[, .(CpG, CHR, POS, MODEL, TEST_R2)], by = "CpG", all.x = TRUE)
if (any(is.na(out$MODEL))) stop("tested CpG(s) missing from models.tsv")
n_test <- nrow(out)
out[, MWAS_P_BONF := pmin(1, MWAS_P * n_test)]
out[, MWAS_FDR := p.adjust(MWAS_P, method = "BH")]
out[, MODEL := sub("^mimosa_", "", MODEL)]
setcolorder(out, c("CpG", "CHR", "POS", "MODEL", "TEST_R2", "NSNP", "NWGT",
                   "MWAS_Z", "MWAS_P", "MWAS_P_BONF", "MWAS_FDR", "MHC"))
setorder(out, MWAS_P)
fwrite(out, paste0(opt$out, ".txt.gz"), sep = "\t")

dropped <- rbind(prep_drop[, .(CpG, stage = "weight_prep", reason)],
                 run_drop[, .(CpG, stage = "fusion", reason)])
fwrite(dropped, paste0(opt$out, ".dropped.tsv"), sep = "\t")

summ <- rbind(data.table(stage = "tested", reason = "tested", n = n_test),
              dropped[, .(n = .N), by = .(stage, reason)][order(stage, -n)])
fwrite(summ, paste0(opt$out, ".summary.tsv"), sep = "\t")

cat("CpG models (chr ", opt$chr, "): ", nrow(pos) + nrow(prep_drop), "; tested ", n_test,
    "; Bonferroni<0.05 ", sum(out$MWAS_P_BONF < 0.05), "; FDR<0.05 ", sum(out$MWAS_FDR < 0.05), "\n", sep = "")
print(summ)
