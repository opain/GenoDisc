#!/usr/bin/env Rscript
# Format the Generation Scotland OSCA EWAS summary statistics (Smith et al. 2024;
# Edinburgh DataShare, CC BY 4.0) to CpG CHR POS Z P N.
#   basic : <trait>_OSCA_EWAS.csv                Z = b / se
#   pcs   : <trait>_OSCA_EWAS_20methPCs.csv      Z = beta_INF / se_INF (20 methylation PCs,
#           inflation-corrected)
# Usage: Rscript format_gs_ewas.R <EWAS_and_EpiScore dir> <out dir>
suppressMessages(library(data.table))
a <- commandArgs(TRUE)
traits <- c(BMI = "bmi", BODYFAT = "body_fat", GLUC = "Glucose", HDL = "HDL_cholesterol",
            TC = "Total_cholesterol", WHR = "whr")
dir.create(a[2], showWarnings = FALSE, recursive = TRUE)
for (t in names(traits)) {
  for (m in c("basic", "pcs")) {
    f <- file.path(a[1], paste0(traits[[t]], "_OSCA_EWAS", if (m == "pcs") "_20methPCs", ".csv"))
    x <- fread(f)
    x <- if (m == "basic") x[, .(CpG = Probe, CHR = Chr, POS = bp, Z = b / se, P = p, N = NMISS)]
         else x[, .(CpG = Probe, CHR = Chr, POS = bp, Z = beta_INF / se_INF, P = P_INF, N = NMISS)]
    x <- x[!is.na(Z) & CHR %in% 1:22]
    if (anyDuplicated(x$CpG)) stop("duplicate CpGs in ", f)
    fwrite(x, file.path(a[2], paste0("GS_", t, "_", m, ".tsv.gz")), sep = "\t")
    cat(t, m, nrow(x), "CpGs; p < 3.6e-8:", sum(x$P < 3.6e-8), "; lambda:",
        round(median(x$Z^2) / qchisq(0.5, 1), 2), "\n")
  }
}
