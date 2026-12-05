#!/usr/bin/env Rscript
# Prepare rebuild-panel sources from public releases (public_sources.csv).
#
# Some rebuild codes are built from a public release instead of the shared
# repository (/scratch/prj/gwas_sumstats/cleaned), because the repository copy
# came under terms that don't cover GenoDisc (see LICENCES.md). The raw
# download is kept, with its README, under <SGWAS>/sources/raw/<code>/. This
# script checks its md5 and writes <SGWAS>/sources/<code>.gz with the column
# names sumstat_cleaner.R reads (A1 = effect allele). build_targets.R uses that
# file in place of the repository copy.
#
#   Rscript prepare_public_sources.R [code ...]   # default: every code listed
suppressMessages(library(data.table))
source("/scratch/prj/neurohackpain/GenoDisc/repo/current/pipeline/misc/secondary_gwas/catalog_lib.R")

SOURCES <- file.path(SGWAS, "sources")
manifest <- fread(file.path(MISC, "public_sources.csv"), colClasses = "character")
codes <- commandArgs(trailingOnly = TRUE)
if (!length(codes)) codes <- manifest$code

prepare <- list(
  # MAGIC, Lagou 2021, sex-combined FG at 1000G density. README: a1 = reference
  # allele, a2 = effect allele; maf is the minor-allele frequency, so it is not
  # passed as FREQ. r2.pred (SS-imp quality) becomes INFO for the cleaner's
  # INFO >= 0.9 filter. Per-SNP N varies widely (SS-imp SNPs from fewer
  # studies), so SNPs below LDSC munge's floor (90th percentile of N / 1.5,
  # taken over the HapMap3 SNPs LDSC keeps) are dropped, as LDSC would.
  GLYC19 = function(raw) {
    d <- fread(cmd = paste("zcat", shQuote(raw)))
    hm3 <- d$rsid %in% fread(WHM3, select = "SNP")$SNP
    d <- d[n >= quantile(n[hm3], 0.9) / 1.5]
    d[, .(SNP = rsid, A1 = toupper(a2), A2 = toupper(a1), BETA = beta, SE = se,
          P = `p-value`, N = n, INFO = r2.pred)]
  },
  # GWAS Catalog harmonised file (GRCh37), Bentham 2015. No N column: the
  # cleaner takes N from targets.csv.
  LUPU01 = function(raw) {
    d <- fread(cmd = paste("zcat", shQuote(raw)))
    d[, .(CHR = chromosome, BP = base_pair_location, SNP = variant_id,
          A1 = effect_allele, A2 = other_allele, BETA = beta, SE = standard_error,
          P = p_value)]
  },
  # ReproGen, Day 2017 (excl. 23andMe). Markername is chr<CHR>:<BP>[:INDEL]
  # (GRCh37); indels dropped. No N or SE: N from targets.csv.
  MENA02F = function(raw) {
    d <- fread(cmd = paste("unzip -p", shQuote(raw), "Menarche_1KG_NatGen2017_WebsiteUpload.txt"))
    d <- d[!grepl(":.*:", Markername)]
    d[, c("CHR", "BP") := tstrsplit(sub("^chr", "", Markername), ":", type.convert = TRUE)]
    d[, .(CHR, BP, A1 = toupper(Allele1), A2 = toupper(Allele2), BETA = Effect, P = Pvalue)]
  },
  # GWAS Catalog GCST90012112 (GRCh37), Ruth 2020, total testosterone in women
  # (UK Biobank, inverse-normal transformed). imputation_quality becomes INFO.
  # No N column: N from targets.csv.
  TT_F_Ruth2020 = function(raw) {
    d <- fread(cmd = paste("zcat", shQuote(raw)))
    d[, .(CHR = chromosome, BP = base_pair_location, SNP = variant_id,
          A1 = effect_allele, A2 = other_allele, FREQ = effect_allele_frequency,
          INFO = imputation_quality, BETA = beta, SE = standard_error, P = p_value)]
  }
)

for (cd in codes) {
  m <- manifest[code == cd]
  if (nrow(m) != 1 || is.null(prepare[[cd]])) stop("no public source recipe for ", cd)
  raw <- file.path(SOURCES, "raw", cd, m$raw_file)
  md5 <- unname(tools::md5sum(raw))
  if (!identical(md5, m$md5)) stop(cd, ": md5 ", md5, " != manifest ", m$md5)
  out <- prepare[[cd]](raw)
  tmp <- file.path(SOURCES, paste0(cd, ".tmp.gz"))
  fwrite(out, tmp, sep = "\t", na = "NA")
  file.rename(tmp, file.path(SOURCES, paste0(cd, ".gz")))
  cat(sprintf("%s: %d rows -> %s\n", cd, nrow(out), file.path(SOURCES, paste0(cd, ".gz"))))
}
