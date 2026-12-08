#!/usr/bin/env Rscript
# Build shiny_apps/output_explorer_embed/data/label_correlations.rds: the between-label
# expression correlation matrices shown under the viewer's Tissue and Developmental stage
# tabs. They depend only on the reference expression files (not on any GWAS), so they are
# computed once here and shipped with the viewer.
#
# For each label set (GTEx tissues, BrainSpan stages, BrainSpan ages) two Pearson matrices
# across genes are stored:
#   raw   - correlation of the expression covariates as tested (log2 scale)
#   resid - correlation after regressing each label on the across-label Average, i.e. the
#           label-specific component MAGMA tests (the pipeline conditions on Average)
#
# Usage: Rscript scripts/make_shiny_label_correlations.R [resdir]
#   resdir defaults to /scratch/prj/neurohackpain/GenoDisc/pipeline_resources

suppressMessages(library(data.table))
args <- commandArgs(TRUE)
resdir <- if (length(args)) args[1] else "/scratch/prj/neurohackpain/GenoDisc/pipeline_resources"
out <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))),
                 "..", "shiny_apps", "output_explorer_embed", "data", "label_correlations.rds")

cor_pair <- function(d, vars, labels) {
  m <- as.matrix(d[, vars, with = FALSE]); colnames(m) <- labels
  res <- apply(m, 2, function(x) resid(lm(x ~ d$Average)))
  list(raw = round(cor(m), 3), resid = round(cor(res), 3))
}

# GTEx tissues, grouped by GTEx tissue group so related tissues sit together
gt <- fread(file.path(resdir, "data/gtex/GTEx_v8_tissue.tsv"))
tl <- fread(file.path(resdir, "data/gtex/Tissue_labels.tsv"))[new %in% names(gt)][order(Group, Tissue)]
tissue <- c(cor_pair(gt, tl$new, tl$Tissue), list(group = setNames(tl$Group, tl$Tissue)))

# BrainSpan stages and ages, in developmental order
bl <- fread(file.path(resdir, "data/brainspan/BrainSpan_labels.tsv"))
bs <- function(file, ty) {
  d <- fread(file.path(resdir, "data/brainspan", file)); l <- bl[type == ty][order(order)]
  cor_pair(d, l$variable, l$label)
}
saveRDS(list(tissue = tissue,
             stage  = bs("BrainSpan_dev_stage.tsv", "stage"),
             age    = bs("BrainSpan_age.tsv", "age")),
        normalizePath(out, mustWork = FALSE))
cat("wrote", normalizePath(out, mustWork = FALSE), "\n")
