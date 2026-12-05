#!/usr/bin/env Rscript
# Validate staged .sumstats.gz files of the REBUILD panel, publish passing ones
# to the live secondary_gwas dir, and refresh their rows in the committed
# catalogue (misc/secondary_gwas/sumstat_repo.csv), which is then published.
#
# Only codes with source = rebuild are touched. Imported codes
# (import_premunged.R) and their catalogue rows are left as they are, and the
# files of retired codes are never removed (old jobs still reference them).
#
# Inputs (in this dir):
#   targets.csv           — driver table (from build_targets.R)
#   targets_excluded.csv  — codes excluded pre-munge (non-EUR / no source)
#   staging/<code>.sumstats.gz — outputs from munge_one.sh
#   logs/munge-<code>.out — per-code worker log
#
# Outputs:
#   rebuild_log.csv                              — status per input code
#   <SGWAS>/<code>.sumstats.gz                   — published files
#   sumstat_repo.csv (committed) -> <SGWAS>/sumstat_repo.csv (+ dated backup)
#
# Validation (catalog_lib.R validate_sumstats): header must be
# CHR SNP BP A1 A2 Z N (same as primary GWAS's
# .cleaned.munged.mergealleles.sumstats.gz), rows >= MIN_SNPS, all SNPs
# subset of w_hm3.snplist.
suppressMessages(library(data.table))
source("/scratch/prj/neurohackpain/GenoDisc/repo/current/pipeline/misc/secondary_gwas/catalog_lib.R")

# Staging lives under SGWAS (not MISC) to keep the ~10GB intermediate
# working directory out of the repo tree.
STAGING <- file.path(SGWAS, "staging")

targets  <- fread(file.path(MISC, "targets.csv"))
excluded <- fread(file.path(MISC, "targets_excluded.csv"))
whm3_set <- fread(WHM3, select = "SNP")$SNP
catalog  <- read_catalog()
rebuild_codes <- catalog[source %in% c("", "rebuild"), code]
retired_codes <- catalog[retired == "T", code]
stopifnot(all(targets$code %in% rebuild_codes))

# --- Validation pass ---------------------------------------------------------

validate_one <- function(code) {
  validate_sumstats(file.path(STAGING, paste0(code, ".sumstats.gz")), whm3_set)
}

check <- lapply(targets$code, validate_one)
targets[, status     := vapply(check, `[[`, "", "status")]
targets[, n_snps_out := vapply(check, `[[`, 0L, "n_snps_out")]
targets[, note       := vapply(check, `[[`, "", "note")]

# --- Build rebuild_log.csv ---------------------------------------------------

log_kept <- targets[, .(code, source_path, status, n_snps_out, note)]
log_excl <- if (nrow(excluded)) excluded[, .(
  code, source_path, status,
  n_snps_out = 0L,
  note = fifelse(!is.na(ancestry) & ancestry != "",
                 paste0("ancestry='", ancestry, "'"), "")
)] else data.table(code=character(), source_path=character(),
                   status=character(), n_snps_out=integer(), note=character())
rebuild_log <- rbindlist(list(log_kept, log_excl), fill = TRUE)
setorder(rebuild_log, status, code)
fwrite(rebuild_log, file.path(MISC, "rebuild_log.csv"))

# --- Publish -----------------------------------------------------------------

shipped <- targets[status == "shipped", code]
cat(sprintf("validation: %d shipped, %d failed (of %d munged) + %d excluded pre-munge\n",
            length(shipped), nrow(targets) - length(shipped),
            nrow(targets), nrow(excluded)))
cat(sprintf("status breakdown: %s\n",
            paste(paste0(names(table(rebuild_log$status)), "=",
                         as.integer(table(rebuild_log$status))),
                  collapse = ", ")))

if (length(shipped) == 0L) {
  stop("No codes passed validation — refusing to touch the live panel.")
}

# --- Replace files -----------------------------------------------------------

# Copy passing staging files. Failing REBUILD codes that used to ship get their
# stale .sumstats.gz REMOVED so downstream jobs can't pick up broken data.
# Imported and retired codes are never removed.
existing <- sub("\\.sumstats\\.gz$", "",
                list.files(SGWAS, pattern = "\\.sumstats\\.gz$"))
to_remove <- setdiff(intersect(existing, rebuild_codes), c(shipped, retired_codes))
for (c in to_remove) {
  fn <- file.path(SGWAS, paste0(c, ".sumstats.gz"))
  if (file.exists(fn)) {
    file.remove(fn)
    cat("removed stale: ", basename(fn), "\n", sep = "")
  }
}
for (c in shipped) {
  src <- file.path(STAGING, paste0(c, ".sumstats.gz"))
  dst <- file.path(SGWAS,   paste0(c, ".sumstats.gz"))
  file.copy(src, dst, overwrite = TRUE)
}
cat("published ", length(shipped), " files to ", SGWAS, "\n", sep = "")

# --- Rebuild sumstat_repo.csv (slim schema) ----------------------------------

auto_short <- function(label) {
  # Strip trailing "(...)", trailing ": <model>" clauses, and squash spaces.
  # Return input unchanged if nothing to strip.
  s <- label
  s <- gsub("\\s*\\([^)]*\\)\\s*", " ", s)
  s <- sub("\\s*:\\s*[^:]+$", "", s)
  s <- gsub("\\s+", " ", s)
  trimws(s)
}

titlecase <- function(x) {
  if (is.null(x) || length(x) == 0) return(x)
  vapply(x, function(v) {
    if (is.na(v) || v == "") return(v)
    words <- strsplit(v, "\\s+")[[1]]
    paste(paste0(toupper(substr(words, 1, 1)),
                 tolower(substr(words, 2, nchar(words)))), collapse = " ")
  }, character(1))
}

ship_meta <- targets[status == "shipped"]
# Column MUST be named `category` — that's what the web app's picker reads
# (modules/secondary_gwas.py, _build_meta: `row.get('category')`).
# The pipeline output `gencor_gwas_list.txt` uses `trait_category` for its
# own copy of this value; don't rename that.
ship_meta[, category := titlecase(trimws(as.character(category)))]

# Manual category overrides for shipped codes whose source `category`
# field is blank. Keep small; if this grows, promote to a curated file.
manual_category <- list(
  URIN07 = "Nephrology"   # eGFRcrea (serum creatinine) — kidney biomarker
)
for (c in names(manual_category)) {
  if (c %in% ship_meta$code &&
      (is.na(ship_meta[code == c, category]) ||
       ship_meta[code == c, category] == "")) {
    ship_meta[code == c, category := manual_category[[c]]]
  }
}
stopifnot(all(!is.na(ship_meta$category) & nzchar(ship_meta$category)))

# short_label: keep curated (non-empty, <=40 chars); else auto-shorten trait_label
sl_raw <- ship_meta$short_label
tl     <- ship_meta$trait_label
short_final <- ifelse(!is.na(sl_raw) & nzchar(trimws(sl_raw)) & nchar(trimws(sl_raw)) <= 40,
                      trimws(sl_raw),
                      auto_short(tl))
ship_meta[, short_label := short_final]

slim <- ship_meta[, .(
  code,
  category,
  trait_label,
  short_label,
  ancestry,
  phenotype_type,
  n_cases,
  n_controls,
  sample_size_discovery,
  pmid
)]
slim[, names(slim) := lapply(.SD, function(x) fifelse(is.na(x), "", as.character(x)))]

# Merge into the committed catalogue: refresh the slim fields of shipped rebuild
# codes, keep every other column (citations, licence, retired, ...) and every
# imported row. Rebuild rows that stopped shipping are dropped unless retired.
keep <- catalog[!(code %in% setdiff(rebuild_codes, c(slim$code, retired_codes)))]
new_rows <- slim[!code %in% keep$code]
upd <- slim[code %in% keep$code]
for (col in setdiff(names(slim), "code")) {
  keep[upd, on = "code", (col) := get(paste0("i.", col))]
}
if (nrow(new_rows)) keep <- rbind(keep, new_rows[, source := "rebuild"], fill = TRUE)
write_catalog(keep)
publish_catalog()
cat("refreshed ", nrow(slim), " rebuild rows; catalogue has ", nrow(keep), " rows\n", sep = "")
