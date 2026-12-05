#!/usr/bin/env Rscript
# Calculate polymethylomic scores (PMS) from observed DNA methylation.
#
# Score file (GenoDisc mwas_mimosa_pms, *.score.txt.gz): clumped CpGs with
#   CpG CHR POS MODEL MWAS_Z MWAS_P
# For each p-value threshold pT, PMS_pT = sum over CpGs with MWAS_P <= pT of MWAS_Z * x,
# where x is the CpG's methylation standardised across the target sample (mean 0, SD 1;
# missing values set to 0, i.e. the mean). The MWAS Z is the weight because it measures
# the association between the trait and genetically predicted methylation, which is
# itself standardised.
#
# Methylation input: a numeric matrix (CpGs x samples or samples x CpGs; orientation is
# detected from which dimension carries the CpG IDs) saved as .rds, or a delimited text
# file with CpG IDs in the first column and one column per sample. Use the same
# processed values as for EWAS / EpiScores (e.g. M-values or beta values after QC);
# standardisation makes the two give similar scores.
#
# Usage:
#   Rscript calc_pms.R --meth meth.rds --score HEIGHT_UKB_mwas_mimosa_pms.score.txt.gz,BMI_UKB_mwas_mimosa_pms.score.txt.gz --out prefix
# Writes <prefix>.pms.tsv (sample + one column per score x pT) and
# <prefix>.coverage.tsv (CpGs in score vs found in the methylation data, per pT).
suppressMessages({ library(optparse); library(data.table) })

pTs <- c(1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 5e-2, 1e-1, 5e-1)

calc_pms <- function(meth, score, name = "PMS") {
  if (sum(score$CpG %in% colnames(meth)) > sum(score$CpG %in% rownames(meth))) meth <- t(meth)
  keep <- intersect(score$CpG, rownames(meth))
  if (!length(keep)) stop("No score CpGs found in the methylation data (check CpG IDs).")
  x <- meth[keep, , drop = FALSE]
  x <- (x - rowMeans(x, na.rm = TRUE)) / apply(x, 1, sd, na.rm = TRUE)
  x[is.na(x)] <- 0                                  # missing -> mean; constant CpGs -> 0
  w <- score$MWAS_Z[match(keep, score$CpG)]
  p <- score$MWAS_P[match(keep, score$CpG)]
  out <- sapply(pTs, function(pt) { s <- p <= pt; if (any(s)) colSums(x[s, , drop = FALSE] * w[s]) else rep(NA_real_, ncol(x)) })
  out <- matrix(out, ncol = length(pTs), dimnames = list(colnames(x), paste0(name, "_pT", format(pTs, scientific = TRUE))))
  cov <- data.table(score = name, pT = pTs,
                    n_CpG_score = sapply(pTs, function(pt) sum(score$MWAS_P <= pt)),
                    n_CpG_found = sapply(pTs, function(pt) sum(p <= pt)))
  list(pms = out, coverage = cov)
}

if (sys.nframe() == 0) {
  opt <- parse_args(OptionParser(option_list = list(
    make_option("--meth", type = "character", help = "Methylation matrix (.rds, or text with CpG IDs in column 1)"),
    make_option("--score", type = "character", help = "Score file(s), comma-separated"),
    make_option("--out", type = "character", help = "Output prefix"))))
  meth <- if (grepl("\\.rds$", opt$meth, ignore.case = TRUE)) readRDS(opt$meth) else {
    d <- fread(opt$meth); m <- as.matrix(d[, -1]); rownames(m) <- d[[1]]; m }
  if (!is.matrix(meth)) meth <- as.matrix(meth)
  res <- lapply(strsplit(opt$score, ",")[[1]], function(f) calc_pms(meth, fread(f), sub("_mwas_mimosa_pms\\.score\\.txt\\.gz$", "", basename(f))))
  pms <- do.call(cbind, lapply(res, `[[`, "pms"))
  fwrite(data.table(sample = rownames(pms), pms), paste0(opt$out, ".pms.tsv"), sep = "\t")
  cov <- rbindlist(lapply(res, `[[`, "coverage"))
  fwrite(cov, paste0(opt$out, ".coverage.tsv"), sep = "\t")
  print(cov)
}
