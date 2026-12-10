#!/usr/bin/Rscript

# Methods-paragraph builders. Each takes (ctx, g, meta) where `g` is the collected
# output[[gwas]] and `meta` is the gwas_list row; returns a Markdown paragraph for a
# block that RAN, or NULL for a block that did not (never "not performed"). Builders
# record the block id in ctx$ran_blocks and cite via writeup_tool()/writeup_ref().
#
# No quantitative value is literal here: numbers come from `g`, versions/citations
# from the registry, and fixed algorithm constants from writeup/params.yaml.
#
# gstr() (defined in format.R) is glue()->character; used instead of the R>=4.1
# native pipe because the pipeline runs R 4.0.2.

library(glue)

# mark a block as having run (so reconciliation can detect requested-but-absent)
.ran <- function(ctx, id) ctx$ran_blocks <- union(ctx$ran_blocks, id)

.is_cross_ancestry <- function(g) isTRUE(pluck(g, "gwas_qc", "cross_ancestry_weights"))

# ---- preprocessing (always runs) --------------------------------------------

methods_preprocessing <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "cleaner_dat", "val")
  .ran(ctx, "preprocessing")
  opt <- ctx$opt
  # val$build is the list returned by extract_build(): list(build=, overlap=).
  bq <- if (!is.null(v)) v$build else NULL
  build <- if (is.list(bq)) bq$build else bq
  if (is.null(build) || length(build) != 1 || is.na(build)) build <- NA
  ref <- writeup_tool(ctx, "ref_1kg_hgdp")
  n_orig  <- if (!is.null(v)) v$n_var_orig else NA
  n_final <- if (!is.null(v)) v$n_snp_final else NA
  info <- cfg_val(ctx, "info", 0.9); maf <- cfg_val(ctx, "maf", 0.01); maf_diff <- cfg_val(ctx, "maf_diff", 0.2)
  build_clause <- if (!is.na(build)) gstr(" The genome build was identified as {build}.") else ""
  count_clause <- if (!is.na(n_orig) && !is.na(n_final)) {
    gstr(" Of {fmt_int(n_orig)} variants in the input, {fmt_int(n_final)} remained after QC.")
  } else if (!is.na(n_final)) {
    gstr(" {fmt_int(n_final)} variants remained after QC.")
  } else ""
  gstr(
    "Summary statistics were quality-controlled and harmonised with the GenoDisc ",
    "cleaning pipeline against the {ref}. Variants were removed if the ",
    "imputation INFO score was below {fmt_num(info, opt)}, if the reported or reference ",
    "minor-allele frequency (MAF) was below {fmt_num(maf, opt)}, or if the reported and ",
    "reference MAF differed by more than {fmt_num(maf_diff, opt)}; alleles were harmonised to ",
    "the reference and strand-ambiguous and duplicate variants resolved.",
    "{build_clause}{count_clause}{.ambig_clause(v, opt, g)}"
  )
}

# Strand-ambiguous (A/T, C/G) variant handling, from <gwas>.cleaned.strand_check.json
# (runs before it existed have none -> "").
.ambig_clause <- function(v, opt, g = NULL) {
  sc <- if (!is.null(v)) v$strand_check else NULL
  if (is.null(sc) || is.null(sc$n_ambig_cleaned)) return("")
  n_amb <- sc$n_ambig_cleaned
  if (is.na(n_amb) || n_amb == 0) return("")  # none passed QC (e.g. reference without A/T, C/G SNPs)
  n_fm  <- if (is.null(sc$n_ambig_in_finemap)) 0 else sc$n_ambig_in_finemap
  base <- gstr(
    " The {fmt_int(n_amb)} strand-ambiguous (A/T, C/G) variants passing QC were used for ",
    "clumping, MAGMA, PoPS and the Manhattan, QQ and locus plots, but excluded from analyses ",
    "aligning effect directions to external data (SMR, TWAS/PWAS, LDSC and heritability).")
  call <- if (is.null(sc$call)) "not_assessed" else sc$call
  frac_txt <- if (!is.null(sc$frac) && !is.na(sc$frac)) gstr(" ({fmt_num(100 * sc$frac, opt)}% of non-ambiguous variants required a strand flip)") else ""
  strand <- switch(call,
    forward = gstr(" The GWAS was consistently on the reference strand{frac_txt}"),
    reverse = gstr(" The GWAS was consistently on the opposite strand to the reference{frac_txt}, so ambiguous alleles were complemented"),
    inconsistent = if (identical(sc$freq_resolution, "used")) {
      gstr(" The GWAS strand was inconsistent{frac_txt}; ambiguous variants were oriented individually using reported allele frequency where MAF was at most 0.4")
    } else {
      gstr(" The GWAS strand was inconsistent{frac_txt} and no directional allele frequency was available to orient ambiguous variants")
    },
    "")
  # Only name COJO / SuSiE when they ran in this job.
  ran <- c(if (!is.null(pluck(g, "snp_assoc", "cojo"))) "COJO",
           if (!is.null(pluck(g, "snp_assoc", "susie"))) "SuSiE fine-mapping")
  meth <- paste(ran, collapse = " and "); meth_or <- paste(ran, collapse = " or ")
  fm <- if (!nzchar(meth)) {
    if (nzchar(strand)) paste0(strand, ".") else ""
  } else if (isTRUE(sc$ambig_finemap) && n_fm > 0) {
    gstr("{strand}, and the {fmt_int(n_fm)} ambiguous variants with an established strand were included in {meth}.")
  } else if (nzchar(strand)) {
    gstr("{strand}; ambiguous variants were not used in {meth_or}.")
  } else gstr(" Ambiguous variants were not used in {meth_or}.")
  paste0(base, fm)
}

# ---- heritability: LDSC -----------------------------------------------------

methods_ldsc_h2 <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "ldsc_dat", "val")
  if (is.null(v)) return(NULL)
  .ran(ctx, "ldsc_h2")
  tool <- writeup_tool(ctx, "ldsc")
  gstr(
    "SNP-based heritability on the observed scale and the LD-score regression ",
    "intercept were estimated with {tool}, using the European-ancestry HapMap3 ",
    "LD scores supplied with the pipeline."
  )
}

methods_sbayesrc <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "sbayesrc_dat", "val")
  if (is.null(v)) return(NULL)
  .ran(ctx, "sbayesrc")
  tool <- writeup_tool(ctx, "sbayesrc")
  nchain <- cfg_val(ctx, "sbayesrc_chain_length", NA); burn <- cfg_val(ctx, "sbayesrc_burn_in", NA)
  mcmc <- if (!is.na(nchain) && !is.na(burn)) gstr(" (MCMC chain length {fmt_int(nchain)}, burn-in {fmt_int(burn)})") else ""
  gstr(
    "Genome-wide SNP-based heritability and polygenicity (the number of variants ",
    "with non-zero effect) were estimated with {tool}, a Bayesian mixed model ",
    "incorporating functional genomic annotations{mcmc}."
  )
}

methods_sbayesrc_r <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "sbayesrc_r_dat", "val")
  if (is.null(v)) return(NULL)
  .ran(ctx, "sbayesrc_r")
  tool <- writeup_tool(ctx, "sbayesrc_r")
  gstr(
    "Genome-wide SNP-based heritability, polygenicity and per-annotation ",
    "heritability enrichment were additionally estimated with the {tool}."
  )
}

methods_sumher <- function(ctx, g, meta) {
  v <- pluck(g, "gwas_qc", "sumher_dat", "val")
  if (is.null(v)) return(NULL)
  .ran(ctx, "sumher")
  tool <- writeup_tool(ctx, "sumher")
  cutoff <- cfg_val(ctx, "sumher_cutoff", NA)
  cut_clause <- if (!is.na(cutoff)) gstr(" with large-effect predictors excluded at a per-SNP heritability cutoff of {fmt_num(cutoff, ctx$opt)}") else ""
  gstr(
    "SNP-based heritability was also estimated with {tool} under the BLD-LDAK ",
    "heritability model from pre-computed HapMap3 tagging files{cut_clause}. The three ",
    "heritability methods assume different models and are not expected to agree."
  )
}

# "a curated set of reference GWAS", naming each with its author-year citation
# when there are few (<= 10), else giving the count. refs = ldsc_gencor_dat$refs
# (absent from bundles packaged before citations were recorded).
gencor_reference_phrase <- function(refs) {
  if (is.null(refs) || nrow(refs) == 0) return("a curated set of reference GWAS")
  n <- nrow(refs)
  if (n > 10) {
    return(paste0("a curated set of ", n, " reference GWAS (listed with their publications in the ",
                  "References tab of the results viewer)"))
  }
  au <- sub(" [A-Z]{1,3}$", "", refs$first_author)
  au <- ifelse(nzchar(au) & au != refs$first_author, paste(au, "et al."), au)
  cite <- trimws(paste0(au, ifelse(nzchar(au) & nzchar(refs$year), ", ", ""), refs$year))
  trait <- ifelse(nzchar(refs$trait_label), refs$trait_label, refs$short_label)
  items <- ifelse(nzchar(cite), paste0(trait, " (", cite, ")"), trait)
  paste0(if (n == 1) "a reference GWAS of " else paste0(n, " reference GWAS: "), oxford(items))
}

methods_gencor <- function(ctx, g, meta) {
  sec    <- pluck(g, "gwas_qc", "ldsc_gencor_dat", "table")
  within <- pluck(g, "gwas_qc", "ldsc_gencor_within_dat", "table")
  if (is.null(sec) && is.null(within)) return(NULL)
  .ran(ctx, "gencor")
  tool <- writeup_tool(ctx, "ldsc_rg")
  parts <- character(0)
  if (!is.null(sec))    parts <- c(parts, gencor_reference_phrase(pluck(g, "gwas_qc", "ldsc_gencor_dat", "refs")))
  if (!is.null(within)) parts <- c(parts, "each pair of submitted European-ancestry GWAS")
  gstr(
    "Genetic correlations were estimated with {tool} between the submitted ",
    "summary statistics and {oxford(parts)}. ",
    "Correlations were corrected for multiple testing across all tested pairs using the ",
    "Benjamini–Hochberg procedure. Following LD Hub {writeup_ref(ctx, 'ldhub')$cite}, an estimate ",
    "was classed as unreliable when either trait had an LDSC SNP-heritability Z-score below 1.5 ",
    "or a mean \u03c7\u00b2 of 1.02 or less, and as requiring caution when either trait had a ",
    "SNP-heritability Z-score below 4."
  )
}

# ---- SNP associations -------------------------------------------------------

methods_clump <- function(ctx, g, meta) {
  d <- pluck(g, "snp_assoc", "clump")
  if (is.null(d)) return(NULL)
  .ran(ctx, "clump")
  tool <- writeup_tool(ctx, "plink")
  ref  <- writeup_tool(ctx, "ref_1kg_hgdp")
  p1 <- param(ctx, "clump", "p1"); r2 <- param(ctx, "clump", "r2"); kb <- param(ctx, "clump", "kb")
  gstr(
    "Independent loci were identified by LD-based clumping ",
    "in {tool} using the {ref}, matched to the GWAS population ",
    "(index-variant P < {fmt_p(p1, ctx$opt)}, r2 < {fmt_num(r2, ctx$opt)}, ",
    "{fmt_int(kb)} kb window). The nearest gene to each index variant was annotated."
  )
}

methods_cojo <- function(ctx, g, meta) {
  d <- pluck(g, "snp_assoc", "cojo")
  if (is.null(d)) return(NULL)
  .ran(ctx, "cojo")
  key <- if (cfg_on(ctx, "manc_cojo")) "manc_cojo" else "gcta_cojo"
  tool <- writeup_tool(ctx, key)
  ref  <- writeup_tool(ctx, "ref_1kg_hgdp")
  p <- param(ctx, "cojo", "p")
  gstr(
    "Conditionally independent association signals were identified by stepwise ",
    "conditional and joint (COJO) analysis with {tool}, using the {ref}, ",
    "matched to the GWAS population (selection threshold P < {fmt_p(p, ctx$opt)})."
  )
}

methods_finemap <- function(ctx, g, meta) {
  d <- pluck(g, "snp_assoc", "susie")
  if (is.null(d)) return(NULL)
  .ran(ctx, "finemap")
  tool <- writeup_tool(ctx, "susie")
  Lp <- param(ctx, "susie", "L_primary"); Ls <- param(ctx, "susie", "L_secondary")
  mhc <- param(ctx, "susie", "mhc_note")
  gstr(
    "Statistical fine-mapping of genome-wide significant loci was performed with ",
    "{tool}, allowing up to {fmt_int(Lp)} causal variants per locus (with a ",
    "single-effect pass allowing {fmt_int(Ls)}); {mhc}. Credible sets were reported ",
    "at the 95% level."
  )
}

# ---- molecular associations -------------------------------------------------

.twas_panel_datasets <- function(ctx) {
  ds <- character(0)
  if (cfg_on(ctx, "twas_panel_psychencode")) ds <- c(ds, "psychencode_twas")
  if (length(cfg_list(ctx, "gtex_weights")) > 0) ds <- c(ds, "gtex_v8")
  if (cfg_on(ctx, "twas_panel_fetal_brain")) ds <- c(ds, "fetal_brain_panel")
  if (cfg_on(ctx, "twas_panel_herv")) ds <- c(ds, "herv_panel")
  ds
}

methods_twas <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "exp", "fusion")
  if (is.null(d) || is.null(d$res)) return(NULL)
  .ran(ctx, "twas")
  fusion <- writeup_tool(ctx, "fusion")
  panels <- d$panels
  n_panel <- if (!is.null(panels)) nrow(panels) else NA
  panel_names <- if (!is.null(panels)) oxford(panels$Panel) else "the selected expression panels"
  n_gene <- if (!is.null(panels)) sum(suppressWarnings(as.numeric(panels$N_gene)), na.rm = TRUE) else NA
  ds <- .twas_panel_datasets(ctx)
  ds_cite <- if (length(ds) > 0) paste0(" using ", oxford(vapply(ds, function(k) writeup_tool(ctx, k), character(1)))) else ""
  herv <- if (cfg_on(ctx, "twas_panel_herv")) ", including the HERV (retrotranscriptome) features," else ""
  cross <- if (.is_cross_ancestry(g)) " As the GWAS is of non-European ancestry, colocalisation was not assessed (the weights are European-trained)." else gstr(" Colocalisation of each significant association was assessed with {writeup_tool(ctx, 'coloc')}.")
  gstr(
    "Transcriptome-wide association analysis (TWAS) was performed with {fusion} across ",
    "{fmt_int(n_panel)} expression SNP-weight {pluralise('panel', n_panel)} ({panel_names}; ",
    "{fmt_int(n_gene)} gene–tissue models){ds_cite}. Associations were corrected ",
    "for multiple testing across all expression panels{herv} using the Benjamini–Hochberg procedure.{cross}"
  )
}

methods_pwas <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "protein", "fusion")
  if (is.null(d) || is.null(d$results)) return(NULL)
  .ran(ctx, "pwas")
  fusion <- writeup_tool(ctx, "fusion")
  ref <- writeup_tool(ctx, "rosmap_banner")
  panels <- d$panels
  panel_names <- if (!is.null(panels)) oxford(panels$Panel) else "the selected protein panels"
  cross <- if (.is_cross_ancestry(g)) " Colocalisation was not assessed for this non-European GWAS." else gstr(" Colocalisation was assessed with {writeup_tool(ctx, 'coloc')}.")
  gstr(
    "Proteome-wide association analysis (PWAS) was performed with {fusion} using ",
    "{ref} protein SNP-weight panels ({panel_names}). Associations were FDR-corrected ",
    "across panels.{cross}"
  )
}

.smr_exp_datasets <- function(ctx) {
  m <- c(
    smr_expression_panel_psychencode = "psychencode_smr",
    smr_expression_panel_metabrain_basalganglia = "metabrain",
    smr_expression_panel_metabrain_cerebellum = "metabrain",
    smr_expression_panel_metabrain_cortex = "metabrain",
    smr_expression_panel_metabrain_hippocampus = "metabrain",
    smr_expression_panel_metabrain_spinalcord = "metabrain",
    smr_expression_panel_eqtlgen = "eqtlgen"
  )
  unique(unname(m[vapply(names(m), function(f) cfg_on(ctx, f), logical(1))]))
}

methods_smr_exp <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "exp", "smr")
  if (is.null(d) || is.null(d$results)) return(NULL)
  .ran(ctx, "smr_exp")
  tool <- writeup_tool(ctx, "smr")
  ds <- .smr_exp_datasets(ctx)
  ds_cite <- if (length(ds) > 0) paste0(" using ", oxford(vapply(ds, function(k) writeup_tool(ctx, k), character(1))), " cis-eQTL data") else ""
  heidi <- if (.is_cross_ancestry(g)) " The HEIDI heterogeneity test was not applied for this non-European GWAS." else " The HEIDI test was used to distinguish pleiotropy/causality from linkage."
  gstr(
    "Summary-data-based Mendelian randomisation (SMR) of gene expression was performed ",
    "with {tool}{ds_cite}. SMR P-values were FDR-corrected across panels.{heidi}"
  )
}

methods_smr_protein <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "protein", "smr")
  if (is.null(d) || is.null(d$results)) return(NULL)
  .ran(ctx, "smr_protein")
  tool <- writeup_tool(ctx, "smr")
  ref <- writeup_tool(ctx, "rosmap_banner")
  gstr(
    "SMR of protein levels was performed with {tool} using {ref} pQTL data, with ",
    "FDR correction of SMR P-values and the HEIDI heterogeneity test applied as above."
  )
}

methods_magma_gene <- function(ctx, g, meta) {
  d <- pluck(g, "mol_assoc", "magma")
  if (is.null(d)) return(NULL)
  .ran(ctx, "magma_gene")
  tool <- writeup_tool(ctx, "magma")
  # Job's MAGMA gene window (config magma_window_up/down); params.yaml holds the defaults.
  up <- cfg_val(ctx, "magma_window_up", param(ctx, "magma", "window_upstream_kb"))
  dn <- cfg_val(ctx, "magma_window_down", param(ctx, "magma", "window_downstream_kb"))
  gstr(
    "Gene-level association was tested with {tool}, mapping variants to genes with a ",
    "{format(as.numeric(up))} kb upstream / {format(as.numeric(dn))} kb downstream window and aggregating variant ",
    "P-values accounting for LD. Gene P-values were FDR-corrected."
  )
}

# ---- effector-gene prioritisation -------------------------------------------

methods_coding <- function(ctx, g, meta) {
  d <- pluck(g, "credset_coding")
  if (is.null(d) || is.null(d$summary)) return(NULL)
  .ran(ctx, "coding")
  csq <- writeup_tool(ctx, "bcftools_csq")
  am  <- writeup_tool(ctx, "alphamissense")
  gstr(
    "The protein-altering potential of each 95% credible set was characterised by ",
    "predicting variant consequences against the Ensembl GRCh37 gene models with ",
    "{csq} and scoring missense variants with {am}. For each credible set the share ",
    "of posterior inclusion probability carried by protein-altering variants was ",
    "summarised to flag a possible coding mechanism."
  )
}

methods_caldera <- function(ctx, g, meta) {
  d <- pluck(g, "caldera")
  if (is.null(d) || (is.data.frame(d) && nrow(d) == 0)) return(NULL)
  .ran(ctx, "caldera")
  cal  <- writeup_tool(ctx, "caldera")
  pops <- writeup_tool(ctx, "pops")
  gc   <- writeup_tool(ctx, "gencode")
  gstr(
    "Candidate causal (effector) genes were prioritised within each 95% credible set ",
    "with {cal}, a pretrained model that scores every nearby protein-coding gene ",
    "({gc}) from its distance to the credible set, its gene-level polygenic priority ",
    "score ({pops}), the credible-set posterior inclusion probability on ",
    "non-synonymous variants in the gene, and the local gene density. Scores are ",
    "normalised to sum to one within a credible set, giving each gene a probability ",
    "of being the causal gene relative to the others at that locus."
  )
}

# ---- drug / gene-set / pathway enrichment -----------------------------------

methods_enrichment <- function(ctx, g, meta) {
  magma_drug <- pluck(g, "tx", "drug", "magma")
  gsea_drug  <- pluck(g, "tx", "drug", "twas_gsea")
  gcsc_drug  <- pluck(g, "tx", "drug", "gcsc")
  cmap       <- pluck(g, "tx", "cmap", "drug")
  if (is.null(magma_drug) && is.null(gsea_drug) && is.null(gcsc_drug) && is.null(cmap)) return(NULL)
  .ran(ctx, "enrichment")
  sentences <- character(0)
  # Cite the Drug Targetor database only within the sentences that actually use it
  # (MAGMA/TWAS-GSEA drug enrichment), not GCSC/CMAP.
  if (!is.null(magma_drug)) {
    sentences <- c(sentences, gstr(
      "Competitive drug-set enrichment was tested with {writeup_tool(ctx, 'magma')} ",
      "over the {writeup_tool(ctx, 'drugtargetor')}."))
  }
  if (!is.null(gsea_drug)) {
    sentences <- c(sentences, gstr(
      "Directional drug-set enrichment of TWAS associations was tested with ",
      "{writeup_tool(ctx, 'twas_gsea')} over the {writeup_tool(ctx, 'drugtargetor')}."))
  }
  if (!is.null(gcsc_drug)) {
    sentences <- c(sentences, gstr(
      "Gene co-regulation score regression drug enrichment was computed with ",
      "{writeup_tool(ctx, 'gcsc')}."))
  }
  if (!is.null(cmap)) {
    sentences <- c(sentences, gstr(
      "TWAS associations were also tested against {writeup_tool(ctx, 'cmap')} drug signatures."))
  }
  # ATC-class enrichment. The same question (are a class's drugs more associated than
  # other drugs?) is scored up to three ways: a competitive Wilcoxon rank-sum of the
  # per-drug statistics (produced by the base DrugTargetor analyses above) and, when the
  # *_gls flags are set, two correlation-aware model-based contrasts (VIF-OLS, GLS).
  atc_wilcox <- !is.null(magma_drug) || !is.null(gsea_drug) || !is.null(gcsc_drug)
  atc_model  <- !is.null(pluck(g, "tx", "atc_gls")) || !is.null(pluck(g, "tx", "atc_gls_magma")) ||
                !is.null(pluck(g, "tx", "atc_vif")) || !is.null(pluck(g, "tx", "atc_vif_magma"))
  if (atc_model) {
    sentences <- c(sentences, gstr(
      "The drugs in each ATC class were tested for enrichment three ways — a competitive ",
      "Wilcoxon rank-sum of the per-drug statistics, and two correlation-aware model-based ",
      "contrasts, {writeup_tool(ctx, 'atc_enrichment_vif')} and ",
      "{writeup_tool(ctx, 'atc_enrichment_gls')} — with FDR correction applied within each ATC level."))
  } else if (atc_wilcox) {
    sentences <- c(sentences, gstr(
      "The drugs in each ATC class were tested for enrichment with a competitive Wilcoxon ",
      "rank-sum of the per-drug statistics, with FDR correction applied within each ATC level."))
  }
  paste0("Drug-repurposing enrichment analyses were performed as follows. ",
         paste(sentences, collapse = " "),
         " All enrichment P-values were FDR-corrected.")
}

methods_pathway <- function(ctx, g, meta) {
  mg <- pluck(g, "tx", "pathway", "magma")
  gs <- pluck(g, "tx", "pathway", "twas_gsea")
  if (is.null(mg) && is.null(gs)) return(NULL)
  .ran(ctx, "pathway")
  tools <- character(0)
  if (!is.null(mg)) tools <- c(tools, writeup_tool(ctx, "magma"))
  if (!is.null(gs)) tools <- c(tools, writeup_tool(ctx, "twas_gsea"))
  ds <- writeup_tool(ctx, "msigdb")
  gstr(
    "Pathway enrichment against user-supplied gene-set collections ({ds}) was tested with ",
    "{oxford(tools)}. P-values were pooled across all gene sets and FDR-corrected."
  )
}

methods_tissue <- function(ctx, g, meta) {
  d <- pluck(g, "tissue", "specific")
  if (is.null(d) || is.null(d$res)) return(NULL)
  .ran(ctx, "tissue")
  tool <- writeup_tool(ctx, "magma")
  gtex <- writeup_tool(ctx, "gtex_v8_expression")
  gstr(
    "Tissue-specific enrichment of gene-level association was tested with {tool} using ",
    "{gtex}, with FDR correction across tissues followed by conditional ",
    "analysis of the significant tissues."
  )
}

methods_brainspan <- function(ctx, g, meta) {
  bs <- pluck(g, "tissue", "brainspan")
  if (is.null(bs) || (is.null(bs$stage) && is.null(bs$age))) return(NULL)
  .ran(ctx, "brainspan")
  tool <- writeup_tool(ctx, "magma")
  ds <- writeup_tool(ctx, "brainspan")
  gstr(
    "Enrichment of gene-level association across brain development was tested with {tool} ",
    "gene-property analysis using the {ds}, processed as in FUMA: genes with average RPKM > 1 ",
    "in at least one label were kept, RPKM was winsorised at 50, and the average log2(RPKM + 1) ",
    "per label was tested for 11 general developmental stages and, separately, 29 ages, ",
    "conditioning on the average expression across labels. P-values were FDR-corrected within ",
    "each label set, followed by conditional analysis of the significant labels."
  )
}

# ---- closing paragraph ------------------------------------------------------

methods_closing <- function(ctx, manifest) {
  ver <- manifest$pipeline_tag %||% (manifest$pipeline_version %||% "unknown")
  commit <- manifest$pipeline_commit
  commit_clause <- if (!is.null(commit) && !is.na(commit)) gstr(" (commit {substr(as.character(commit), 1, 10)})") else ""
  gstr(
    "All analyses were orchestrated by the GenoDisc post-GWAS pipeline ",
    "(version {ver}{commit_clause}) and are available through the GenoDisc web server ",
    "[CITE: GenoDisc paper]. Results were explored with the GenoDisc Output Viewer ",
    "[CITE: GenoDisc paper]."
  )
}
