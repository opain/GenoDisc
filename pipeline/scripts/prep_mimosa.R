#!/usr/bin/env Rscript
# Convert MIMOSA whole-blood DNAm prediction models (Melton et al. 2024,
# Zenodo 8400313) to FUSION .wgt.RDat files + a .pos file, for the internal
# MWAS analysis (rules/mwas.smk). Internal/experimental.
#
# Each MIMOSA cg*.rds (or ch.*.rds) is a list of 5 models in fixed order
# ElNet, MNet, SCAD, MCP, LASSO; each model is list(ok, mQTL data.frame,
# weights (for allele a1), test R2, lambda).
#
# Model selection mirrors MIMOSA-MWAS.R (its p_Union): the model with the
# highest test R2 (first on ties; empty R2 = unusable); the CpG is dropped if
# max R2 <= 0.005, if that model is flagged unsatisfactory, if any |w| >= 10,
# or if all weights are 0. Internally inconsistent files are dropped as
# 'malformed_model' (expected: 1 CpG); more than --max_malformed is an error.
#
# FUSION encoding (verified against FUSION.assoc_test.R, opain fork 4635dd1):
# single-column wgt.matrix 'mimosa_<method>' (so FUSION can only use the
# MIMOSA-selected model), cv.performance rows rsq (= test R2) / pval (= NA),
# hsq defined (FUSION reads a stale hsq from the previous file otherwise).
# There is no hsq filter in this FUSION version, so no CpG is dropped by hsq.

suppressMessages(library(data.table))
suppressMessages(library(optparse))

opt <- parse_args(OptionParser(option_list = list(
  make_option("--models_dir", type = "character", help = "Directory of MIMOSA *.rds files"),
  make_option("--anno", type = "character", help = "IlluminaHumanMethylation450kanno.rds (MIMOSA repo)"),
  make_option("--out_dir", type = "character", help = "Output dir (gets <panel>.pos and <panel>/)"),
  make_option("--panel", type = "character", default = "MIMOSA.BLOOD.DNAM"),
  make_option("--n", type = "integer", default = 27750L, help = "GoDMC training N (for .pos N)"),
  make_option("--min_r2", type = "double", default = 0.005, help = "MIMOSA's max-test-R2 threshold"),
  make_option("--max_malformed", type = "integer", default = 10L)
)))
for (k in c("models_dir", "anno", "out_dir")) if (is.null(opt[[k]])) stop("--", k, " is required")

methods <- c("ElNet", "MNet", "SCAD", "MCP", "LASSO")
anno <- as.data.frame(readRDS(opt$anno))
if (!all(c("chr", "pos") %in% names(anno))) stop("annotation lacks chr/pos columns")

files <- list.files(opt$models_dir, pattern = "\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("no .rds files in ", opt$models_dir)
ids <- sub("\\.rds$", "", basename(files))
missing_anno <- setdiff(ids, rownames(anno))
if (length(missing_anno)) stop(length(missing_anno), " CpGs not in the 450K annotation, e.g. ",
                               paste(head(missing_anno), collapse = ", "))

wdir <- file.path(opt$out_dir, opt$panel)
dir.create(wdir, recursive = TRUE, showWarnings = FALSE)

pos <- vector("list", length(files)); drop <- vector("list", length(files))
for (i in seq_along(files)) {
  id <- ids[i]
  x <- readRDS(files[i])
  if (!is.list(x) || length(x) != 5) stop(id, ": expected a list of 5 models, got length ", length(x))
  names(x) <- methods

  ok <- vapply(x, function(m) isTRUE(m[[1]]), logical(1))
  r2 <- vapply(x, function(m) if (length(m[[4]]) == 0) NA_real_ else as.numeric(m[[4]][1]), numeric(1))
  ok[is.na(r2)] <- FALSE
  maxr2 <- suppressWarnings(max(r2, na.rm = TRUE))
  cg_chr <- sub("^chr", "", anno[id, "chr"])
  cg_pos <- anno[id, "pos"]

  reason <- NA_character_
  if (!is.finite(maxr2) || maxr2 <= opt$min_r2) {
    reason <- "max_test_r2_le_0.005"
  } else {
    b <- which(r2 == maxr2)[1]
    s <- x[[b]][[2]]
    w <- suppressWarnings(as.numeric(x[[b]][[3]]))
    if (!ok[b]) {
      reason <- "best_model_flagged_unsatisfactory"
    } else if (!is.data.frame(s) || length(w) != nrow(s) ||
               !all(c("SNP", "SNPChr", "SNPPos", "a1", "a2") %in% names(s)) ||
               any(as.character(s$SNPChr) != cg_chr)) {
      reason <- "malformed_model"
    } else {
      w[is.na(w)] <- 0
      if (max(abs(w)) >= 10) reason <- "best_model_abs_weight_ge_10"
      else if (all(w == 0)) reason <- "best_model_all_zero_weights"
    }
  }
  if (!is.na(reason)) {
    drop[[i]] <- data.table(CpG = id, CHR = cg_chr, POS = cg_pos, reason = reason)
    next
  }

  mod <- paste0("mimosa_", tolower(methods[b]))
  wgt.matrix <- matrix(w, ncol = 1, dimnames = list(s$SNP, mod))
  snps <- data.frame(V1 = s$SNPChr, V2 = s$SNP, V3 = 0, V4 = s$SNPPos,
                     V5 = toupper(s$a1), V6 = toupper(s$a2), stringsAsFactors = FALSE)
  cv.performance <- matrix(c(maxr2, NA), nrow = 2, dimnames = list(c("rsq", "pval"), mod))
  hsq <- c(NA_real_, NA_real_)
  hsq.pv <- NA_real_
  N.tot <- opt$n
  wgt <- file.path(opt$panel, paste0(id, ".wgt.RDat"))
  save(wgt.matrix, snps, cv.performance, hsq, hsq.pv, N.tot, file = file.path(opt$out_dir, wgt))

  pos[[i]] <- data.table(PANEL = opt$panel, WGT = wgt, ID = id, CHR = cg_chr, P0 = cg_pos, P1 = cg_pos,
                         N = opt$n, MODEL = mod, TEST_R2 = maxr2, N_SNP = nrow(s), N_NONZERO = sum(w != 0))
}
pos <- rbindlist(pos)
drop <- rbindlist(drop)
if (nrow(drop) == 0) drop <- data.table(CpG = character(), CHR = character(), POS = integer(), reason = character())

n_bad <- sum(drop$reason == "malformed_model")
if (n_bad > opt$max_malformed) stop(n_bad, " malformed MIMOSA models (> --max_malformed ", opt$max_malformed,
                                    "); the download may be corrupt")
if (nrow(pos) == 0) stop("no CpG models converted")

fwrite(pos[, .(CpG = ID, CHR, POS = P0, MODEL, TEST_R2, N_SNP, N_NONZERO)],
       file.path(opt$out_dir, paste0(opt$panel, ".models.tsv")), sep = "\t")
fwrite(drop, file.path(opt$out_dir, paste0(opt$panel, ".dropped.tsv")), sep = "\t")
# .pos is written last: it is the rule's output, so it only exists when everything succeeded.
fwrite(pos[, .(PANEL, WGT, ID, CHR, P0, P1, N)], file.path(opt$out_dir, paste0(opt$panel, ".pos")), sep = " ")

cat("MIMOSA files:", length(files), " converted:", nrow(pos), " dropped:", nrow(drop), "\n")
if (nrow(drop)) print(table(drop$reason))
print(table(pos$MODEL))
