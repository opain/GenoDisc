#!/usr/bin/Rscript
# Standard QC report for an SMR panel built by the qtl_sumstats_besd adapter.
# Aggregates the per-chromosome adapter QC (<qc_dir>/chr<c>.json + .top.tsv) and
# the dataset's eGenes/top-effects file into {panel_dir}/{panel}.qc.json:
#
#   probes      - input, annotated (GENCODE), in the BESD; eGenes (q < 0.05)
#   variants    - total input, % present in the panel-ancestry LD reference
#   top_snps    - % of eGenes whose own top cis-eQTL SNP is in the LD reference
#                 (and survives every filter into the BESD)
#   alleles     - same-orientation vs swapped matches, strand-flip-only and
#                 duplicate-rsID drops, strand-ambiguous + indel input counts,
#                 frequency discordance (|diff| > 0.2) vs the reference
#   n_filter    - pairs/variants removed by the per-SNP sample-size filter
suppressMessages({library(optparse); library(data.table); library(jsonlite)})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--pipeline_dir", type = "character"),
  make_option("--registry", type = "character"),
  make_option("--panel", type = "character"),
  make_option("--qc_dir", type = "character"),
  make_option("--egenes", type = "character"),
  make_option("--fetch_stats", type = "character"),
  make_option("--out", type = "character")
)))
options(pipeline_dir = opt$pipeline_dir)
source(file.path(opt$pipeline_dir, "scripts", "functions", "panel_registry.R"))
e <- Filter(function(x) identical(x$id, opt$panel), load_panel_registry(opt$registry))[[1]]
q <- e$ingest$qtl

per <- lapply(1:22, function(c) read_json(file.path(opt$qc_dir, paste0("chr", c, ".json"))))
s <- function(f) sum(vapply(per, function(p) as.numeric(f(p) %||% 0), numeric(1)))
top <- rbindlist(lapply(1:22, function(c) fread(file.path(opt$qc_dir, paste0("chr", c, ".top.tsv")))))
top[, gid := sub("\\..*$", "", probe)]

eg <- fread(opt$egenes, select = c(q$egenes$gene_col, q$egenes$q_col))
setnames(eg, c("gene", "qval"))
eg[, gid := sub("\\..*$", "", gene)]
sig <- unique(eg[qval < 0.05, gid])
tsig <- top[gid %in% sig]

n_var_in  <- s(function(p) p$n_variants_input)
n_var_ref <- s(function(p) p$n_variants_in_ld_ref)
fr <- Filter(Negate(is.null), lapply(per, function(p) p$freq_vs_ref))

out <- list(
  panel = opt$panel, analysis = "SMR", adapter = "qtl_sumstats_besd",
  ancestry = e$ancestry, genome_build = e$genome_build, declared_n = e$sample_size,
  freq_source = q$freq, id_mapping = q$id_mapping,
  probe_annotation = sprintf("%s v%s", q$probe_annotation$source, q$probe_annotation$version),
  fetch = read_json(opt$fetch_stats),
  probes = list(
    n_input = s(function(p) p$n_probes_input),
    n_unannotated_dropped = s(function(p) p$n_probes_unannotated_dropped),
    n_in_besd = s(function(p) p$n_probes_besd),
    n_genes_in_egenes_file = uniqueN(eg$gid),
    n_egenes_fdr05 = length(sig)),
  variants = list(
    n_pairs_input = s(function(p) p$n_pairs_input),
    n_pairs_in_besd = s(function(p) p$n_pairs_besd),
    n_input = n_var_in,
    n_indel_or_multichar = s(function(p) p$n_variants_indel_or_multichar),
    n_strand_ambiguous = s(function(p) p$n_variants_strand_ambiguous),
    n_in_ld_ref = n_var_ref,
    pct_in_ld_ref = 100 * n_var_ref / n_var_in,
    n_in_besd = s(function(p) p$n_variants_besd)),
  top_snps = list(
    n_egenes_with_top_snp = nrow(tsig),
    pct_egene_top_snp_in_ld_ref = 100 * mean(tsig$top_in_ld_ref),
    pct_egene_top_snp_in_besd = 100 * mean(tsig$top_in_besd)),
  alleles = list(
    n_matched_same_orientation = s(function(p) p$alleles$n_matched_same_orientation),
    n_matched_swapped = s(function(p) p$alleles$n_matched_swapped),
    n_strand_flip_only_dropped = s(function(p) p$alleles$n_strand_flip_only_dropped),
    n_duplicate_rsid_dropped = s(function(p) p$alleles$n_duplicate_rsid_dropped),
    n_freq_0_or_1_set_na = s(function(p) p$n_variants_freq_0_or_1_set_na),
    freq_vs_ref = if (length(fr)) list(
      compared = fr[[1]]$compared,
      n = sum(vapply(fr, function(f) as.numeric(f$n), numeric(1))),
      n_diff_gt_0.2 = sum(vapply(fr, function(f) as.numeric(f$n_diff_gt_0.2), numeric(1))),
      pct_diff_gt_0.2 = 100 * sum(vapply(fr, function(f) as.numeric(f$n_diff_gt_0.2), numeric(1))) /
                        sum(vapply(fr, function(f) as.numeric(f$n), numeric(1)))) else NULL),
  n_filter = if (!is.null(q$n_filter)) list(
    min_fraction_of_max = q$n_filter$min_fraction_of_max,
    threshold = per[[1]]$n_filter$threshold,
    observed_max_n = max(vapply(per, function(p) as.numeric(p$n_filter$observed_max_n), numeric(1))),
    pairs_removed = s(function(p) p$n_filter$pairs_removed),
    pct_pairs_removed = 100 * s(function(p) p$n_filter$pairs_removed) / s(function(p) p$n_pairs_input),
    variants_removed = s(function(p) p$n_filter$variants_removed)) else NA  # NA -> JSON null
)
write_json(out, opt$out, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = 4), "\n")
