#!/usr/bin/env Rscript
# Polymethylation score file from MIMOSA MWAS results (rules/mwas.smk,
# mwas_mimosa_pms): p-value thresholding + clumping with IFRisk, using the
# predicted methylation of the EUR reference to measure CpG-CpG correlation.
# Writes the clumped CpGs with their MWAS Z (the score weights) and IFRisk's
# per-pT CpG counts. IFRisk's scores in the reference individuals are discarded.
suppressMessages({ library(optparse); library(data.table) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--mwas", type = "character", help = "{gwas}_mwas_mimosa.txt.gz"),
  make_option("--pred", type = "character", help = "Reference predicted methylation"),
  make_option("--ifrisk", type = "character", help = "IFRisk.V1.0.R"),
  make_option("--clump_r2", type = "numeric"),
  make_option("--cor_window", type = "numeric"),
  make_option("--pts", type = "character"),
  make_option("--out", type = "character", help = "Output prefix")
)))

tmp <- paste0(opt$out, "_ifrisk")
unlink(paste0(tmp, c(".in.txt", ".score", ".NFeat", "-GeRS.csv", ".log")))
m <- fread(opt$mwas)
fwrite(m[, .(PANEL = "MIMOSA.BLOOD.DNAM", FILE = CpG, ID = CpG, CHR, P0 = POS, P1 = POS,
             TWAS.Z = MWAS_Z, TWAS.P = MWAS_P)], paste0(tmp, ".in.txt"), sep = " ")

status <- system2("Rscript", c("--vanilla", opt$ifrisk, "--twas_results", paste0(tmp, ".in.txt"),
                               "--target_gene_exp", opt$pred, "--clump_thresh", opt$clump_r2,
                               "--cor_window", opt$cor_window, "--pTs", opt$pts, "--clump_mhc", "T",
                               "--output", tmp))
if (status != 0 || !file.exists(paste0(tmp, ".score"))) stop("IFRisk failed; see ", tmp, ".log")

s <- fread(paste0(tmp, ".score"))
if (anyDuplicated(s$FILE) || !all(s$FILE %in% m$CpG)) stop("Unexpected IFRisk .score contents")
sc <- m[match(s$FILE, CpG), .(CpG, CHR, POS, MODEL, MWAS_Z, MWAS_P)]
stopifnot(all.equal(sc$MWAS_Z, s$TWAS.Z, tolerance = 1e-4))
setorder(sc, MWAS_P)
fwrite(sc, paste0(opt$out, ".score.txt.gz"), sep = "\t")
nf <- fread(paste0(tmp, ".NFeat"))
setnames(nf, c("pT", "N_CpG", "N_CpG_clumped"))
fwrite(nf, paste0(opt$out, ".NFeat.tsv"), sep = "\t")
file.rename(paste0(tmp, ".log"), paste0(opt$out, ".ifrisk.log"))
unlink(paste0(tmp, c(".in.txt", ".score", ".NFeat", "-GeRS.csv")))
cat("MWAS CpGs:", nrow(m), " clumped CpGs in score file:", nrow(sc), "\n")
print(nf)
