#!/usr/bin/env Rscript
# LDSC SNP-h2 diagnostics for every reference (secondary) GWAS, for the LD Hub
# reliability flags shown in the web app's reference picker and reference-GWAS docs.
# Maintainer tool: re-run after adding references (only new / changed ones are run).
#
# Writes <secondary_dir>/ldsc_h2_qc.csv (code, h2, h2_se, h2_z, mean_chi2, lambda_gc,
# intercept, intercept_se, reliability, reliability_note) and keeps the per-reference
# LDSC logs in <secondary_dir>/ldsc_h2/. Criteria: scripts/functions/gencor_reliability.R.
#
# Usage: Rscript scripts/reference_gwas_h2_qc.R --secondary_dir DIR --resdir DIR \
#          --python /path/to/ldsc-env/bin/python2.7 [--ncores 4]

suppressMessages({library(data.table); library(parallel)})
args <- commandArgs(TRUE)
arg <- function(flag, default = NULL) {
  i <- match(flag, args); if (is.na(i)) default else args[i + 1]
}
secondary_dir <- arg("--secondary_dir"); resdir <- arg("--resdir")
python <- arg("--python", "python2.7"); ncores <- as.integer(arg("--ncores", "4"))
stopifnot(!is.null(secondary_dir), !is.null(resdir))
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "functions", "gencor_reliability.R"))

log_dir <- file.path(secondary_dir, "ldsc_h2"); dir.create(log_dir, showWarnings = FALSE)
ss <- list.files(secondary_dir, pattern = "\\.sumstats\\.gz$", full.names = TRUE)
code <- sub("\\.sumstats\\.gz$", "", basename(ss))
logf <- file.path(log_dir, paste0(code, ".log"))
todo <- !file.exists(logf) | file.mtime(logf) < file.mtime(ss)
cat(sprintf("%d references; running LDSC --h2 for %d\n", length(ss), sum(todo)))

ld <- file.path(resdir, "data", "ldsc", "eur_w_ld_chr/")
invisible(mclapply(which(todo), function(i) {
  system2(python, c(file.path(resdir, "software", "ldsc", "ldsc.py"), "--h2", ss[i],
                    "--ref-ld-chr", ld, "--w-ld-chr", ld, "--out", sub("\\.log$", "", logf[i])),
          stdout = FALSE, stderr = FALSE)
}, mc.cores = ncores))

val <- function(lines, pat) {
  x <- grep(pat, lines, value = TRUE)[1]
  if (is.na(x)) return(c(NA_real_, NA_real_))
  est <- suppressWarnings(as.numeric(sub(" .*", "", sub("^[^:]*: *", "", x))))
  se <- if (grepl("\\(", x)) suppressWarnings(as.numeric(sub("\\).*", "", sub(".*\\(", "", x)))) else NA_real_
  c(est, se)
}
res <- rbindlist(lapply(seq_along(code), function(i) {
  l <- if (file.exists(logf[i])) readLines(logf[i], warn = FALSE) else character(0)
  h2 <- val(l, "^Total Observed scale h2:"); int <- val(l, "^Intercept:")
  z <- if (!is.na(h2[2]) && h2[2] > 0) h2[1] / h2[2] else NA_real_
  chi2 <- val(l, "^Mean Chi\\^2:")[1]
  r <- if (is.na(h2[1])) list(status = NA_character_, reasons = character(0))
       else gencor_trait_reliability(z, chi2, int[1], "reference GWAS")
  data.table(code = code[i], h2 = h2[1], h2_se = h2[2], h2_z = round(z, 2), mean_chi2 = chi2,
             lambda_gc = val(l, "^Lambda GC:")[1], intercept = int[1], intercept_se = int[2],
             reliability = r$status, reliability_note = paste(r$reasons, collapse = "; "))
}))
out <- file.path(secondary_dir, "ldsc_h2_qc.csv")
fwrite(res, out)
cat("wrote", out, "\n"); print(table(res$reliability, useNA = "ifany"))
