#!/usr/bin/Rscript
# Prepare BrainSpan developmental gene-expression covariates for MAGMA gene-property
# analysis, following FUMA (Watanabe et al. 2017, FUMA tutorial "3. BrainSpan"):
#   - gene-level RPKM (genes_matrix_csv.zip), 524 samples, primary ID Ensembl
#   - labels: 11 general developmental stages, and 29 ages (ages with < 3 samples dropped)
#   - genes kept if mean RPKM per label > 1 in at least one label (separately per label set)
#   - RPKM winsorised at 50, then mean of log2(RPKM + 1) per label
#   - an 'Average' column (mean across labels) that MAGMA conditions on
# Output (tab-separated, MAGMA --gene-covar format): entrez, <label columns>, Average

library(data.table)
library(optparse)

option_list = list(
  make_option("--zip", type="character", help="Path to BrainSpan genes_matrix_csv.zip"),
  make_option("--gene_loc", type="character", help="MAGMA NCBI37.3.gene.loc (Entrez IDs to keep)"),
  make_option("--out_dir", type="character", help="Output directory")
)
opt = parse_args(OptionParser(option_list=option_list))

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
tmp <- tempfile('brainspan_'); dir.create(tmp)
unzip(opt$zip, exdir = tmp)

expr <- as.matrix(fread(file.path(tmp, 'expression_matrix.csv'), header = FALSE)[, -1])
rows <- fread(file.path(tmp, 'rows_metadata.csv'))
cols <- fread(file.path(tmp, 'columns_metadata.csv'))
stopifnot(nrow(expr) == nrow(rows), ncol(expr) == nrow(cols))
cat('Samples:', ncol(expr), '| genes:', nrow(expr), '\n')

check <- function(what, got, expected) {
  if (got != expected) {
    cat('WARNING:', what, '=', got, '(FUMA reports', expected, ')\n')
  } else {
    cat(what, '=', got, '(matches FUMA)\n')
  }
}
check('Samples', ncol(expr), 524)

# Age in days since conception-ish ordering key: pcw < mos < yrs
age_num  <- as.numeric(sub(' .*', '', cols$age))
age_unit <- sub('^[0-9]+ ', '', cols$age)
age_weeks <- ifelse(age_unit == 'pcw', age_num,
             ifelse(age_unit == 'mos', 40 + age_num * 52 / 12,
             ifelse(age_unit == 'yrs', 40 + age_num * 52, NA)))
stopifnot(!anyNA(age_weeks))

# 11 general developmental stages (BrainSpan technical white paper / FUMA).
# Late infancy is 6-12 months: the "1 yrs" donor (H376.VIII.51) is a 12-month sample
# (labelled "12M" in BrainSpan's sample/RIN table), so it belongs to Late infancy and
# Early childhood starts at 2 yrs. With this assignment the stage covariates reproduce
# FUMA's BrainSpan stage results exactly (verified against FUMA's own MAGMA output).
stage_def <- data.table(
  label = c('Early prenatal', 'Early mid-prenatal', 'Late mid-prenatal', 'Late prenatal',
            'Early infancy', 'Late infancy', 'Early childhood', 'Late childhood',
            'Adolescence', 'Young adulthood', 'Middle adulthood'),
  unit  = c('pcw', 'pcw', 'pcw', 'pcw', 'mos', 'mos', 'yrs', 'yrs', 'yrs', 'yrs', 'yrs'),
  lo    = c(8, 13, 19, 25, 0, 6, 2, 6, 12, 20, 40),
  hi    = c(12, 18, 24, 38, 5, 11, 5, 11, 19, 39, Inf)
)
stage <- rep(NA_character_, nrow(cols))
for (k in seq_len(nrow(stage_def))) {
  s <- stage_def[k]
  stage[age_unit == s$unit & age_num >= s$lo & age_num <= s$hi] <- s$label
}
stage[cols$age == '1 yrs'] <- 'Late infancy'
stopifnot(!anyNA(stage))

# 29 ages: exclude ages with < 3 samples
age_n <- table(cols$age)
age <- ifelse(cols$age %in% names(age_n)[age_n >= 3], cols$age, NA_character_)
check('Ages (>= 3 samples)', length(unique(na.omit(age))), 29)
check('Developmental stages', length(unique(stage)), 11)

# MAGMA-safe variable names
safe_name <- function(x) gsub('[^A-Za-z0-9]+', '_', x)

gene_loc <- fread(opt$gene_loc, header = FALSE)
magma_entrez <- unique(gene_loc$V1)

build_covar <- function(label, label_order, type, expected_genes) {
  keep_s <- !is.na(label)
  lab <- factor(label[keep_s], levels = label_order)
  x <- expr[, keep_s, drop = FALSE]
  # Mean RPKM per label; keep genes with mean > 1 in at least one label
  avg_rpkm <- sapply(levels(lab), function(l) rowMeans(x[, lab == l, drop = FALSE]))
  keep_g <- apply(avg_rpkm, 1, function(v) any(v > 1))
  check(paste0('Genes retained (', type, ')'), sum(keep_g), expected_genes)
  x <- x[keep_g, , drop = FALSE]
  # Winsorise at 50, log2(RPKM + 1), average per label
  x[x > 50] <- 50
  x <- log2(x + 1)
  covar <- sapply(levels(lab), function(l) rowMeans(x[, lab == l, drop = FALSE]))
  colnames(covar) <- paste0(if (type == 'age') 'age_' else '', safe_name(levels(lab)))
  covar <- as.data.table(covar)
  covar[, Average := rowMeans(.SD)]
  # Ensembl (primary ID) -> Entrez, restricted to genes in the MAGMA gene annotation.
  # Use BrainSpan's Entrez ID where MAGMA knows it, else fall back to a unique
  # gene-symbol match against the MAGMA gene.loc (as the GTEx prep does).
  entrez <- rows$entrez_id[keep_g]
  sym <- rows$gene_symbol[keep_g]
  sym_map <- gene_loc[!(V6 %in% V6[duplicated(V6)]), setNames(V1, V6)]
  miss <- is.na(entrez) | !(entrez %in% magma_entrez)
  entrez[miss] <- unname(sym_map[sym[miss]])
  covar <- cbind(entrez = entrez, covar)
  covar <- covar[!is.na(entrez) & entrez %in% magma_entrez]
  covar <- covar[!duplicated(entrez)]
  cat('Genes after Entrez mapping to MAGMA gene.loc (', type, '):', nrow(covar), '\n')
  labels <- data.table(
    variable = colnames(covar)[!(colnames(covar) %in% c('entrez', 'Average'))],
    label = levels(lab), type = type, order = seq_along(levels(lab)),
    n_samples = as.integer(table(lab)))
  list(covar = covar, labels = labels)
}

stage_res <- build_covar(stage, stage_def$label, 'stage', 19601)
age_levels <- unique(cols$age[order(age_weeks)])
age_levels <- age_levels[age_levels %in% age]
age_res <- build_covar(age, age_levels, 'age', 21001)

fwrite(stage_res$covar, file.path(opt$out_dir, 'BrainSpan_dev_stage.tsv'), sep = '\t')
fwrite(age_res$covar, file.path(opt$out_dir, 'BrainSpan_age.tsv'), sep = '\t')
fwrite(rbind(stage_res$labels, age_res$labels), file.path(opt$out_dir, 'BrainSpan_labels.tsv'), sep = '\t')
print(rbind(stage_res$labels, age_res$labels))
unlink(tmp, recursive = TRUE)
cat('Done\n')
