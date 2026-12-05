#!/usr/bin/env Rscript
# Validate MIMOSA MWAS polymethylation score (PMS) files against
#   (a) an independent MWAS of the same trait (summary-level score test), and
#   (b) an observed-methylation EWAS (Generation Scotland, full summary statistics).
# Inputs are described in ../comparisons.tsv; paths are relative to the data dir.
# Writes one table per comparison type to <data>/results/.
# Usage: Rscript validate.R <data_dir> <comparisons.tsv> <CorMat.RDS>
suppressMessages({ library(data.table); library(Matrix) })
a <- commandArgs(TRUE)
dd <- a[1]; cmp <- fread(a[2]); cm <- readRDS(a[3])
K <- cm$K
pts <- c(5e-1, 1e-1, 5e-2, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6)
nperm <- 10000
dir.create(file.path(dd, "results"), showWarnings = FALSE)
mwas_path <- function(g) file.path(dd, "out/results", g, "mwas/mimosa", paste0(g, "_mwas_mimosa.txt.gz"))
score_path <- function(g) file.path(dd, "out/results", g, "mwas/mimosa/pms", paste0(g, "_mwas_mimosa_pms.score.txt.gz"))

# Sign-flip null with whole chromosomes as blocks: keeps any correlation between
# CpGs on the same chromosome (LD, co-methylation) and only assumes independence
# between chromosomes.
chr_flip_p <- function(w, z, chr, stat) {
  u <- unique(chr); idx <- match(chr, u)
  obs <- stat(w, z)
  null <- replicate(nperm, stat(w * sample(c(-1, 1), length(u), TRUE)[idx], z))
  (sum(abs(null) >= abs(obs)) + 1) / (nperm + 1)
}
# Leave-one-chromosome-out jackknife SE of a correlation.
jk_se <- function(x, y, chr) {
  u <- unique(chr); g <- length(u)
  if (g < 3) return(NA_real_)
  th <- vapply(u, function(c) cor(x[chr != c], y[chr != c]), numeric(1))
  sqrt((g - 1) / g * sum((th - mean(th))^2))
}
quad <- function(s) sum(s$w * as.vector(K[s$CpG, s$CpG] %*% s$w))   # w'Rw, R kept sparse

set.seed(1)
mm <- list(); me <- list(); gw <- list()
for (i in seq_len(nrow(cmp))) {
  r <- cmp[i]
  sc <- fread(score_path(r$discovery)); disc <- fread(mwas_path(r$discovery))
  sc <- sc[CpG %in% rownames(K)]
  if (r$type == "mwas") {
    val <- fread(mwas_path(r$validation))
    for (pt in pts) {
      s <- sc[MWAS_P <= pt & CpG %in% val$CpG]
      if (nrow(s) < 2) next
      s[, `:=`(w = MWAS_Z, z = val[match(s$CpG, CpG), MWAS_Z])]
      v <- quad(s)
      mm[[length(mm) + 1]] <- data.table(
        trait = r$trait, discovery = r$discovery, validation = r$validation, pT = pt,
        n_score = sc[MWAS_P <= pt, .N], n_used = nrow(s), wRw_over_ww = v / sum(s$w^2),
        Z_pms = sum(s$w * s$z) / sqrt(v), P_pms = 2 * pnorm(-abs(sum(s$w * s$z) / sqrt(v))),
        P_chrflip = chr_flip_p(s$w, s$z, s$CHR, function(w, z) sum(w * z)),
        sign_agree = mean(sign(s$w) == sign(s$z)), cor_Z = if (nrow(s) > 2) cor(s$w, s$z) else NA_real_)
    }
  } else {
    ew <- fread(file.path(dd, r$validation))   # CpG CHR POS Z P N
    n_ew <- median(ew$N)
    for (pt in pts) {
      s <- sc[MWAS_P <= pt & CpG %in% ew$CpG]
      if (nrow(s) < 2) next
      s[, `:=`(w = MWAS_Z, z = ew[match(s$CpG, CpG), Z])]
      v <- quad(s)
      # Approximate correlation between the PMS and the trait in the EWAS sample:
      # sum(w_i r_i) / sqrt(w'Rw), r_i = Z_i / sqrt(N), with R from predicted
      # methylation (observed co-methylation is not available here).
      r_hat <- sum(s$w * s$z / sqrt(n_ew)) / sqrt(v)
      cz <- if (nrow(s) > 2) cor(s$w, s$z) else NA_real_
      se <- if (nrow(s) > 3) jk_se(s$w, s$z, s$CHR) else NA_real_
      me[[length(me) + 1]] <- data.table(
        trait = r$trait, discovery = r$discovery, ewas = r$label, pT = pt,
        n_score = sc[MWAS_P <= pt, .N], n_used = nrow(s),
        sign_agree = mean(sign(s$w) == sign(s$z)),
        P_sign = binom.test(sum(sign(s$w) == sign(s$z)), nrow(s))$p.value,
        cor_Z = cz, cor_Z_jkse = se,
        Z_pms = sum(s$w * s$z) / sqrt(v),
        P_chrflip = chr_flip_p(s$w, s$z, s$CHR, function(w, z) sum(w * z)),
        r_hat = r_hat, r2_hat = r_hat^2)
    }
    # Genome-wide, unclumped: do MWAS associations carry over to the EWAS?
    d <- merge(disc[, .(CpG, CHR, MWAS_Z, MWAS_P_BONF)], ew[, .(CpG, Z, P)], by = "CpG")
    b <- d[MWAS_P_BONF < 0.05]
    gw[[length(gw) + 1]] <- data.table(
      trait = r$trait, discovery = r$discovery, ewas = r$label,
      n_mwas = nrow(disc), n_ewas = nrow(ew), n_shared = nrow(d),
      cor_Z_all = cor(d$MWAS_Z, d$Z), cor_Z_all_jkse = jk_se(d$MWAS_Z, d$Z, d$CHR),
      n_bonf = nrow(b), bonf_mean_chisq_ewas = mean(b$Z^2), other_mean_chisq_ewas = mean(d[!CpG %in% b$CpG, Z^2]),
      bonf_ewas_p_lt_1e4 = sum(b$P < 1e-4), all_ewas_p_lt_1e4_pct = 100 * mean(d$P < 1e-4),
      bonf_sign_agree = if (nrow(b)) mean(sign(b$MWAS_Z) == sign(b$Z)) else NA_real_,
      bonf_sign_agree_ewas_p_lt_1e4 = if (nrow(b[P < 1e-4])) mean(sign(b[P < 1e-4]$MWAS_Z) == sign(b[P < 1e-4]$Z)) else NA_real_)
  }
  cat("done:", r$trait, r$type, r$discovery, "->", r$validation, "\n")
}
fwrite(rbindlist(mm), file.path(dd, "results/mwas_vs_mwas.tsv"), sep = "\t")
fwrite(rbindlist(me), file.path(dd, "results/mwas_vs_ewas.tsv"), sep = "\t")
fwrite(rbindlist(gw), file.path(dd, "results/mwas_vs_ewas_genomewide.tsv"), sep = "\t")
