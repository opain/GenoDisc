#!/usr/bin/env Rscript
# Signed correlation matrix of predicted methylation in the EUR reference
# (rules/mwas.smk, build_mimosa_cormat). Pairs are kept when they would be
# compared by IFRisk clumping (CpG windows padded by --pad, then within
# --cor_window: |POS_i - POS_j| < cor_window + 2 * pad) and r^2 >= --min_r2.
# Signs are kept (unlike TWAS-GSEA's |r|) and no positive-definite repair is
# applied; the result is a sparse symmetric matrix over all predicted CpGs,
# block-diagonal by chromosome.
suppressMessages({ library(optparse); library(data.table); library(Matrix) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--pred", type = "character", help = "Predicted methylation (FID IID <CpG>...)"),
  make_option("--pos", type = "character", help = "Panel .pos file (ID, CHR, P0)"),
  make_option("--cor_window", type = "numeric", default = 5e6),
  make_option("--pad", type = "numeric", default = 5e5),
  make_option("--min_r2", type = "numeric", default = 0.01),
  make_option("--out", type = "character", help = "Output .RDS")
)))

x <- fread(opt$pred)
ids <- names(x)[-1:-2]
pos <- fread(opt$pos)
info <- pos[match(ids, ID), .(CpG = ID, CHR, POS = P0)]
if (anyNA(info$CHR)) stop("Predicted CpGs missing from .pos")
setorder(info, CHR, POS)
maxd <- opt$cor_window + 2 * opt$pad
thr <- sqrt(opt$min_r2)

trip <- list(); off <- 0L
for (chr in unique(info$CHR)) {
  cg <- info[CHR == chr, CpG]
  X <- scale(as.matrix(x[, ..cg]))
  R <- crossprod(X) / (nrow(X) - 1)
  keep <- abs(R) >= thr & abs(outer(info[CHR == chr, POS], info[CHR == chr, POS], "-")) < maxd
  w <- which(keep, arr.ind = TRUE)
  trip[[length(trip) + 1]] <- data.table(i = w[, 1] + off, j = w[, 2] + off, r = R[w])
  off <- off + length(cg)
  cat("chr", chr, ": ", length(cg), " CpGs, ", (nrow(w) - length(cg)) / 2, " pairs kept\n", sep = "")
}
trip <- rbindlist(trip)
K <- sparseMatrix(i = trip$i, j = trip$j, x = trip$r, dims = c(nrow(info), nrow(info)),
                  dimnames = list(info$CpG, info$CpG))
saveRDS(list(K = K, info = info, params = list(cor_window = opt$cor_window, pad = opt$pad, min_r2 = opt$min_r2,
                                               n_ref = nrow(x))), opt$out)
cat("CpGs:", nrow(info), " non-zero entries:", length(K@x), " reference N:", nrow(x), "\n")
