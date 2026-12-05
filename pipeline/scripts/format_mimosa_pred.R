#!/usr/bin/env Rscript
# Format FeaturePred output for the MIMOSA DNAm panel (rules/mwas.smk,
# predict_mimosa_methylation). FeaturePred is run with --all_mod T, so its
# columns are named <PANEL>.<CpG>.mimosa_<model>; rename them to the CpG ID.
# CpGs that could not be predicted, or whose prediction is constant/missing in
# the reference (no non-zero-weight SNP available), are written to --unpredicted
# with a reason and dropped. Every CpG in the .pos file must be accounted for.
suppressMessages({ library(optparse); library(data.table) })

opt <- parse_args(OptionParser(option_list = list(
  make_option("--pred", type = "character", help = "FeaturePred Reference_Expression_<panel>.txt.gz"),
  make_option("--pos", type = "character", help = "Panel .pos file"),
  make_option("--panel", type = "character", help = "Panel name (column prefix)"),
  make_option("--out", type = "character", help = "Output predicted methylation (.txt.gz)"),
  make_option("--unpredicted", type = "character", help = "Output table of CpGs not predicted")
)))

x <- fread(opt$pred)
stopifnot(identical(names(x)[1:2], c("FID", "IID")))
feat <- names(x)[-1:-2]
pat <- paste0("^", gsub(".", "\\.", opt$panel, fixed = TRUE), "\\.(.+)\\.mimosa_(elnet|mnet|scad|mcp|lasso)$")
bad <- feat[!grepl(pat, feat)]
if (length(bad)) stop("Unexpected FeaturePred column names, e.g. ", paste(head(bad, 3), collapse = ", "))
ids <- sub(pat, "\\1", feat)
if (anyDuplicated(ids)) stop("More than one model column for CpG(s): ", paste(head(ids[duplicated(ids)], 3), collapse = ", "))
setnames(x, c("FID", "IID", ids))

ok <- vapply(x[, -1:-2], function(v) !anyNA(v) && sd(v) > 0, logical(1))
pos <- fread(opt$pos)
extra <- setdiff(ids, pos$ID)
if (length(extra)) stop("Predicted CpGs not in .pos: ", paste(head(extra, 3), collapse = ", "))

un <- rbind(
  data.table(CpG = ids[!ok], reason = "constant_or_missing_in_reference"),
  data.table(CpG = setdiff(pos$ID, ids), reason = "prediction_failed"))
fwrite(un, opt$unpredicted, sep = "\t")
fwrite(x[, c(TRUE, TRUE, ok), with = FALSE], opt$out, sep = " ")
cat("CpGs in .pos:", nrow(pos), " predicted:", sum(ok), " not predicted:", nrow(un), "\n")
print(table(un$reason))
