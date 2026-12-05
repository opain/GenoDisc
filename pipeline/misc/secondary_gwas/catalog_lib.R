# Shared helpers for the reference ("secondary") GWAS panel.
#
# The committed catalogue misc/secondary_gwas/sumstat_repo.csv is the source of
# truth. publish_catalog() copies it to the live resource dir, where the web app
# (modules/secondary_gwas.py) and package_results.R read it.
#
# Codes come from two routes, recorded in the `source` column:
#   rebuild            - re-munged from /scratch/prj/gwas_sumstats/cleaned by
#                        build_targets.R -> munge_one.sh -> validate_and_publish.R
#   imported:<set>     - pre-munged files imported by import_premunged.R
# validate_and_publish.R only ever touches `rebuild` codes.
#
# `retired` = T hides a code from the submission picker. Its file is kept, so
# reruns of old jobs that selected it still resolve.
suppressMessages(library(data.table))

GD_ROOT      <- "/scratch/prj/neurohackpain/GenoDisc"
SGWAS        <- file.path(GD_ROOT, "pipeline_resources/data/secondary_gwas")
WHM3         <- file.path(GD_ROOT, "pipeline_resources/data/ldsc/w_hm3.snplist")
MISC         <- file.path(GD_ROOT, "repo/current/pipeline/misc/secondary_gwas")
CATALOG      <- file.path(MISC, "sumstat_repo.csv")
MIN_SNPS     <- 500000L
EXPECTED_HDR <- c("CHR", "SNP", "BP", "A1", "A2", "Z", "N")

CATALOG_COLS <- c(
  "code", "category", "trait_label", "short_label", "ancestry", "phenotype_type",
  "n_cases", "n_controls", "sample_size_discovery", "n_type",
  "first_author", "year", "pmid", "doi", "url",
  "source", "retired", "replaced_by",
  "licence", "conditions", "permission_status", "permission_note",
  # licence audit (see LICENCES.md and licence_audit.tsv)
  "access", "includes_23andme", "acknowledgement", "terms_url", "audit_verdict", "audit_date"
)

# Columns a re-import must not overwrite once recorded: the permission tracking
# and the audited licence fields, which supersede the manifest's first record.
AUDIT_COLS <- c("licence", "conditions", "permission_status", "permission_note",
                "access", "includes_23andme", "acknowledgement", "terms_url",
                "audit_verdict", "audit_date")

read_catalog <- function(path = CATALOG) {
  cat_dt <- fread(path, colClasses = "character", encoding = "UTF-8")
  setnames(cat_dt, names(cat_dt)[1], "code")  # tolerate a BOM on the first header
  for (col in setdiff(CATALOG_COLS, names(cat_dt))) cat_dt[, (col) := ""]
  stopifnot(!anyDuplicated(cat_dt$code))
  cat_dt[]
}

write_catalog <- function(cat_dt, path = CATALOG) {
  extra <- setdiff(names(cat_dt), CATALOG_COLS)
  out <- copy(cat_dt)[, c(CATALOG_COLS, extra), with = FALSE]
  for (col in names(out)) set(out, which(is.na(out[[col]])), col, "")
  setorder(out, category, short_label, code)
  fwrite(out, path)
  invisible(out)
}

# Copy the committed catalogue to the live dir, backing up the live copy once a day.
publish_catalog <- function(path = CATALOG, sgwas = SGWAS) {
  live <- file.path(sgwas, "sumstat_repo.csv")
  bak  <- paste0(live, ".bak-", format(Sys.Date(), "%Y%m%d"))
  if (file.exists(live) && !file.exists(bak)) file.copy(live, bak)
  stopifnot(file.copy(path, live, overwrite = TRUE))
  cat("published catalogue -> ", live, "\n", sep = "")
}

# House format check: exact header, >= MIN_SNPS rows, every SNP in w_hm3.
validate_sumstats <- function(path, whm3_set) {
  if (!file.exists(path) || file.size(path) == 0) {
    return(list(status = "munge_failed", n_snps_out = 0L, note = "file missing / empty"))
  }
  d <- tryCatch(fread(path), error = function(e) list(err = conditionMessage(e)))
  if (is.list(d) && !is.data.table(d)) {
    return(list(status = "munge_failed", n_snps_out = 0L, note = paste0("fread: ", d$err)))
  }
  if (!identical(names(d), EXPECTED_HDR)) {
    return(list(status = "munge_failed", n_snps_out = nrow(d),
                note = paste0("bad header: ", paste(names(d), collapse = ","))))
  }
  n <- nrow(d)
  if (n < MIN_SNPS) {
    return(list(status = "low_snp_count", n_snps_out = n,
                note = paste0("only ", n, " variants (< ", MIN_SNPS, ")")))
  }
  n_off <- sum(!(d$SNP %in% whm3_set))
  if (n_off > 0L) {
    return(list(status = "not_hm3", n_snps_out = n, note = paste0(n_off, " SNPs outside w_hm3")))
  }
  list(status = "shipped", n_snps_out = n, note = "")
}
