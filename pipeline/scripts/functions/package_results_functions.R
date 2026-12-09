#!/usr/bin/Rscript

# Skip a per-GWAS output that was not produced (e.g. an EUR-only analysis such as
# LDSC/TWAS/SMR/MAGMA run on a non-EUR GWAS, whose report.smk targets are gated to
# EUR) instead of erroring on the missing file: return NULL if `path` is absent,
# else reader(path, ...). Use ONLY for per-GWAS OUTPUT files - resource files
# (ATC table, GTEx tissue labels, FUSION .pos, etc.) always exist and are read
# directly.
read_if_exists <- function(path, reader = readLines, ...) {
  if (!file.exists(path)) return(NULL)
  reader(path, ...)
}

process_cleaner_log<-function(config, gwas){

  # Identify outdir
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  # Create empty list to store output
  dat<-list()

  # Read in log file
  dat$log<-readLines(paste0(outdir,'/results/',gwas,'/gwas_sumstat/',gwas,'.cleaned.log'))

  # Create val list to store specific values of interest from the log file
  dat$val<-list()

  # Identify number of variants in original GWAS file
  dat$val$n_var_orig<-as.numeric(gsub(' variants.','',gsub('GWAS contains ','',dat$log[grepl('GWAS contains \\d+ variants\\.', dat$log)])))

  # Identify the genome build identified in the GWAS
  dat$val$build<-extract_build(dat$log)

  # Identify the number of SNPs in the GWAS after QC
  dat$val$n_snp_final<-as.numeric(gsub(' variants remain.','',gsub('After removal of SNPs with SE == 0, ','',dat$log[grepl('After removal of SNPs with SE == 0, ', dat$log)])))

  # Test statistic summaries. These are only logged by GenoUtils >= the pin that
  # replaced the FOCUS munge step, so scalar_or_na() keeps older logs (which
  # lack the lines) from collapsing downstream tables to zero rows - see the
  # comment in extract_build() below.
  dat$val$lambda_gc<-scalar_or_na(as.numeric(gsub('Lambda GC = ','',dat$log[grepl('Lambda GC = ', dat$log)])))
  dat$val$max_chi2<-scalar_or_na(as.numeric(gsub('Max chi-square = ','',dat$log[grepl('Max chi-square = ', dat$log)])))
  dat$val$n_sig_snp<-scalar_or_na(as.numeric(gsub(' variants with P < 5e-8.','',dat$log[grepl(' variants with P < 5e-8.', dat$log, fixed = TRUE)], fixed = TRUE)))

  # Strand-ambiguous (A/T, C/G) variant handling (written by sumstat_prep_i; absent
  # for runs before it existed -> NULL). A named list: call (forward / reverse /
  # inconsistent / not_assessed), frac, freq_resolution, n_ambig_cleaned,
  # n_ambig_in_finemap, ambig_finemap, ...
  sc_path<-paste0(outdir,'/results/',gwas,'/gwas_sumstat/',gwas,'.cleaned.strand_check.json')
  dat$val$strand_check<-if(file.exists(sc_path)) jsonlite::fromJSON(sc_path) else NULL

  return(dat)
}

# Collapse a zero-length or multi-element regex result to a single value, so a
# missing log line yields NA rather than numeric(0).
scalar_or_na<-function(x){
  if(length(x) != 1) return(NA_real_)
  x
}

extract_build<-function(x){
  match_lines<-x[grepl('match: ', x)]
  build_names<-gsub(' match:.*','',match_lines)
  target_pct<-as.numeric(gsub('%.*','',gsub('.* match: ','',match_lines)))/100

  best_match<-list()
  if(length(match_lines) == 0){
    # No CHR/BP-based build match was logged - e.g. the cleaner fell back to
    # matching by SNP ID instead (sumstat_cleaner_functions.R's rsid_avail
    # branch), which never logs a "match: " line or sets target_build. Return
    # scalar NAs rather than character(0)/numeric(0) so downstream table
    # construction (e.g. shiny_apps/*/mod_gwas_qc.R, create_report.Rmd) gets a
    # normal 1-row result instead of silently collapsing to 0 rows.
    best_match$build<-NA_character_
    best_match$overlap<-NA_real_
  } else {
    best_match$build<-build_names[which.max(target_pct)]
    best_match$overlap<-max(target_pct)
  }

  return(best_match)
}

process_ldsc_log<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'ldsc', return_obj = F) == "T"){

    # LDSC h2 runs per-population (EUR uses eur_w_ld_chr; non-EUR uses Pan-UKB
    # UKBB.{POP} LD scores). If the log is absent (e.g. the target was skipped for
    # an unsupported population), return NULL rather than erroring.
    ldsc_log_path<-paste0(outdir,'/results/',gwas,'/ldsc/',gwas,'_ldsc_res.log')
    if(!file.exists(ldsc_log_path)) return(NULL)

    dat<-list()

    dat$log<-readLines(ldsc_log_path)

    dat$val<-list()
    tmp<-gsub('Total Observed scale h2: ','',dat$log[grepl('Total Observed scale h2:', dat$log)])
    dat$val$obs_h2_est<-as.numeric(gsub(' .*','',tmp))
    dat$val$obs_h2_se<-as.numeric(gsub('\\)','',gsub('.*\\(','',tmp)))

    tmp<-gsub('Intercept: ','',dat$log[grepl('Intercept: ', dat$log)])
    dat$val$int_est<-as.numeric(gsub(' .*','',tmp))
    dat$val$int_se<-as.numeric(gsub('\\)','',gsub('.*\\(','',tmp)))

  }

  return(dat)
}

process_sbayesrc <- function(config, gwas){
  # SBayesRC SNP-heritability + polygenicity (produced by scripts/sbayesrc.R).
  # h2 is summarised from the post-burn-in MCMC trace: posterior MODE (point
  # estimate for a near-zero skewed posterior), 95% HPD interval, and posterior
  # mean/SD (the SD is the SE). The post-burn-in hsq samples are carried through
  # so the viewer can plot the posterior density. Gated on the sbayesrc flag;
  # returns NULL when not run or no file for this GWAS (e.g. a skipped AMR/SAS GWAS).
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  if(read_param(config = config, param = 'sbayesrc', return_obj = F) != "T") return(NULL)

  csv_path <- paste0(outdir, '/results/', gwas, '/sbayesrc/', gwas, '.GW.sbayesrc.clean.csv')
  if(!file.exists(csv_path)) return(NULL)

  tab <- fread(csv_path)
  dat <- list()
  dat$val <- list(
    h2_mode     = as.numeric(tab$h2_mode[1]),
    h2_mean     = as.numeric(tab$h2_mean[1]),
    h2_sd       = as.numeric(tab$h2_sd[1]),
    h2_hpd_low  = as.numeric(tab$h2_hpd_low[1]),
    h2_hpd_high = as.numeric(tab$h2_hpd_high[1]),
    n_ess       = if (!is.null(tab$n_ess)) as.numeric(tab$n_ess[1]) else NA_real_,
    n_nonzero   = as.numeric(tab$n_nonzero[1]),
    n_snp_total = as.numeric(tab$n_snp_total[1]),
    pi_est      = as.numeric(tab$pi_est[1])
  )

  # Post-burn-in hsq posterior samples (for the viewer's density plot).
  samples_path <- paste0(outdir, '/results/', gwas, '/sbayesrc/', gwas, '.GW.sbayesrc.h2_samples.txt')
  if(file.exists(samples_path)){
    s <- suppressWarnings(as.numeric(readLines(samples_path)))
    dat$h2_samples <- s[!is.na(s)]
  }
  return(dat)
}

process_sbayesrc_r <- function(config, gwas){
  # SBayesRC (R-package route) SNP-heritability + polygenicity (scripts/sbayesrc_r.R).
  # The R package reports the posterior MEAN + SD of hsq (from .parRes); unlike the
  # gctb-binary method it does not expose a per-iteration trace, so there is no
  # mode / HPD / ESS / density. Gated on sbayesrc_r; NULL when not run or no file
  # for this GWAS (e.g. a skipped AMR/SAS GWAS).
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  if(read_param(config = config, param = 'sbayesrc_r', return_obj = F) != "T") return(NULL)

  csv_path <- paste0(outdir, '/results/', gwas, '/sbayesrc_r/', gwas, '.GW.sbayesrc_r.clean.csv')
  if(!file.exists(csv_path)) return(NULL)

  tab <- fread(csv_path)
  dat <- list()
  dat$val <- list(
    h2_mean     = as.numeric(tab$h2_mean[1]),
    h2_sd       = as.numeric(tab$h2_sd[1]),
    n_nonzero   = as.numeric(tab$n_nonzero[1]),
    n_snp_total = as.numeric(tab$n_snp_total[1]),
    pi_est      = as.numeric(tab$pi_est[1])
  )
  # Per-annotation h2 enrichment (LDSC baseline-LD v2.2). The R package writes
  # <prefix>.AnnoPerSnpHsqEnrichment (Annotation / Enrich / SD); sbayesrc_r.R copies
  # it out as {gwas}.AnnoPerSnpHsqEnrichment. Surfaced in the viewer enrichment view.
  enrich_path <- paste0(outdir, '/results/', gwas, '/sbayesrc_r/', gwas, '.AnnoPerSnpHsqEnrichment')
  if(file.exists(enrich_path)) dat$enrich <- tryCatch(fread(enrich_path), error = function(e) NULL)
  return(dat)
}

process_sumher <- function(config, gwas){
  # LDAK SumHer SNP-heritability (BLD-LDAK model; scripts/sumher.R). A third,
  # independent SNP-h2 estimate alongside LDSC and SBayesRC, on a different
  # heritability model, so it is not expected to agree with them. Reports the
  # point estimate + SD, the BLD-LDAK model label, and reference-SNP missingness
  # (n_tagging / n_matched / prop_missing + a warning flag). Gated on sumher;
  # NULL when not run or no file for this GWAS (e.g. a skipped AMR GWAS).
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  if(read_param(config = config, param = 'sumher', return_obj = F) != "T") return(NULL)

  csv_path <- paste0(outdir, '/results/', gwas, '/sumher/', gwas, '.sumher.clean.csv')
  if(!file.exists(csv_path)) return(NULL)

  tab <- fread(csv_path)
  dat <- list()
  dat$val <- list(
    h2              = as.numeric(tab$h2[1]),
    h2_sd           = as.numeric(tab$h2_sd[1]),
    model           = as.character(tab$model[1]),
    n_tagging       = as.numeric(tab$n_tagging[1]),
    n_matched       = as.numeric(tab$n_matched[1]),
    prop_missing    = as.numeric(tab$prop_missing[1]),
    missing_warning = as.logical(tab$missing_warning[1]),
    converged       = if (!is.null(tab$converged)) as.logical(tab$converged[1]) else NA,
    n_excluded_cutoff = if (!is.null(tab$n_excluded_cutoff)) as.numeric(tab$n_excluded_cutoff[1]) else NA_real_,
    logl_null       = if (!is.null(tab$logl_null)) as.numeric(tab$logl_null[1]) else NA_real_,
    logl_alt        = if (!is.null(tab$logl_alt)) as.numeric(tab$logl_alt[1]) else NA_real_,
    cutoff          = as.numeric(tab$cutoff[1])
  )
  dat$meta <- list(
    ldak_banner = if (!is.null(tab$ldak_banner)) as.character(tab$ldak_banner[1]) else NA_character_
  )
  # Enrichment table (.enrich) kept for provenance (not surfaced in the viewer yet).
  enrich_path <- paste0(outdir, '/results/', gwas, '/sumher/', gwas, '.enrich')
  if(file.exists(enrich_path)) dat$enrich <- tryCatch(fread(enrich_path), error = function(e) NULL)
  # LDAK screen log (provenance).
  log_path <- paste0(outdir, '/results/', gwas, '/sumher/', gwas, '.ldak.log')
  if(file.exists(log_path)) dat$meta$log <- paste(readLines(log_path), collapse = '\n')
  return(dat)
}

process_ldsc_gencor <- function(config, gwas){

  outdir      <- read_param(config = config, param = 'outdir',           return_obj = F)
  gencor_path <- read_param(config = config, param = 'gencor_gwas_list', return_obj = F)
  if (is.null(gencor_path) || is.na(gencor_path) || gencor_path == '') return(NULL)

  dat <- list()

  csv_path <- paste0(outdir, '/results/', gwas, '/gencor/', gwas, '_gencor_res.csv')
  dat$table <- if (file.exists(csv_path)) fread(csv_path) else NULL

  log_dir   <- paste0(outdir, '/results/', gwas, '/gencor/')
  log_files <- list.files(log_dir, pattern = paste0('^', gwas, '__.*\\.log$'), full.names = TRUE)
  if (length(log_files) > 0) {
    log_names <- sub(paste0('^', gwas, '__'), '', sub('\\.log$', '', basename(log_files)))
    dat$logs  <- setNames(lapply(log_files, readLines), log_names)
  } else {
    dat$logs  <- list()
  }

  dat$refs <- gencor_reference_citations(gencor_path)

  return(dat)
}

# Citation metadata of the reference GWAS a job used, for the viewer's rG table
# and References tab. Read from the reference catalogue (sumstat_repo.csv) next
# to the reference files the job's gencor_gwas_list points at. NULL when the
# list or catalogue can't be read (the viewer then shows no citations).
gencor_reference_citations <- function(gencor_path) {
  if (!file.exists(gencor_path)) return(NULL)
  lst <- tryCatch(fread(gencor_path, sep = ' ', select = c('name', 'path')), error = function(e) NULL)
  if (is.null(lst) || nrow(lst) == 0) return(NULL)
  cat_path <- file.path(dirname(lst$path[1]), 'sumstat_repo.csv')
  if (!file.exists(cat_path)) return(NULL)
  cat_dt <- tryCatch(fread(cat_path, colClasses = 'character', encoding = 'UTF-8'), error = function(e) NULL)
  if (is.null(cat_dt)) return(NULL)
  setnames(cat_dt, names(cat_dt)[1], 'code')
  want <- c('code', 'short_label', 'trait_label', 'first_author', 'year', 'pmid', 'doi', 'url',
            'n_cases', 'n_controls', 'sample_size_discovery', 'n_type', 'source')
  for (col in setdiff(want, names(cat_dt))) cat_dt[, (col) := '']
  refs <- cat_dt[code %in% lst$name, ..want]
  if (nrow(refs) == 0) NULL else refs[]
}

process_ldsc_gencor_within <- function(config, gwas){
  # Same shape as process_ldsc_gencor but for the within-primary-list rG
  # produced by the gencor_within Snakemake rules. Gated on the
  # gencor_within_gwas_list flag rather than a gencor_gwas_list path.

  gate <- read_param(config = config, param = 'gencor_within_gwas_list', return_obj = F)
  if (is.null(gate) || is.na(gate) || gate != 'T') return(NULL)

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  dat <- list()

  csv_path <- paste0(outdir, '/results/', gwas, '/gencor_within/', gwas, '_gencor_within_res.csv')
  dat$table <- if (file.exists(csv_path)) fread(csv_path) else NULL

  log_dir   <- paste0(outdir, '/results/', gwas, '/gencor_within/')
  log_files <- list.files(log_dir, pattern = paste0('^', gwas, '__.*\\.log$'), full.names = TRUE)
  if (length(log_files) > 0) {
    log_names <- sub(paste0('^', gwas, '__'), '', sub('\\.log$', '', basename(log_files)))
    dat$logs  <- setNames(lapply(log_files, readLines), log_names)
  } else {
    dat$logs  <- list()
  }

  return(dat)
}

process_susie<-function(outdir, gwas, L){
  # Fine-mapping is EUR-only (EUR LD panel); for a non-EUR GWAS the output is
  # absent, so return NULL rather than erroring on the missing file.
  csv_path<-NULL
  if(L==1){
  csv_path<-paste0(outdir,'/results/',gwas,'/finemap/',gwas,'.GW.finemap.L1.csv')
  }
  if(L==10){
  csv_path<-paste0(outdir,'/results/',gwas,'/finemap/',gwas,'.GW.finemap.csv')
  }
  if(is.null(csv_path) || !file.exists(csv_path)) return(NULL)
  dat<-fread(csv_path)

  dat$variable<-NULL
  dat$Gene[is.na(dat$Gene)]<-'None'
  dat<-dat[order(dat$CHR, dat$BP),]

  return(dat)
}

# Full-locus per-SNP PIP table for the locus-plot baseline (one row per locus
# SNP: locus, SNP, CHR, BP, pip, cs, L). NULL on jobs predating process_finemap's
# locus_pip output, so the viewer falls back to credible-set members only.
process_susie_locus_pip<-function(outdir, gwas, L){
  f<-paste0(outdir,'/results/',gwas,'/finemap/',gwas,
            if(L==1) '.GW.finemap.locus_pip.L1.csv' else '.GW.finemap.locus_pip.csv')
  if(!file.exists(f)) return(NULL)
  d<-fread(f)
  if(nrow(d) == 0 || all(is.na(d$SNP))) return(NULL)
  d[order(d$CHR, d$BP),]
}

# Per-locus r^2-to-lead table (locus, SNP, r2) for the association panel's LD
# colouring. NULL on older jobs.
process_susie_ld_to_lead<-function(outdir, gwas){
  f<-paste0(outdir,'/results/',gwas,'/finemap/',gwas,'.GW.finemap.ld_to_lead.csv')
  if(!file.exists(f)) return(NULL)
  d<-fread(f)
  if(nrow(d) == 0 || all(is.na(d$SNP))) return(NULL)
  d
}

# Per-locus recombination-rate track (locus, BP, rate) for the association panel.
process_susie_recomb<-function(outdir, gwas){
  f<-paste0(outdir,'/results/',gwas,'/finemap/',gwas,'.GW.finemap.recomb.csv')
  if(!file.exists(f)) return(NULL)
  d<-fread(f)
  if(nrow(d) == 0 || all(is.na(d$BP))) return(NULL)
  d
}

tidy_panel_names<-function(x){

  # Mapping from raw panel names to display-friendly labels. Any panel not in
  # this lookup falls through to its original name so new / unknown panels are
  # not silently dropped.
  panel_map <- c(
    # GTEx v8 tissues (FUSION panels named after the GTEx tissue)
    "Adipose_Subcutaneous"                  = "Adipose - Subcutaneous (GTEx)",
    "Adipose_Visceral_Omentum"              = "Adipose - Visceral omentum (GTEx)",
    "Adrenal_Gland"                         = "Adrenal gland (GTEx)",
    "Artery_Aorta"                          = "Artery - Aorta (GTEx)",
    "Artery_Coronary"                       = "Artery - Coronary (GTEx)",
    "Artery_Tibial"                         = "Artery - Tibial (GTEx)",
    "Brain_Amygdala"                        = "Brain - Amygdala (GTEx)",
    "Brain_Anterior_cingulate_cortex_BA24"  = "Brain - Anterior cingulate cortex BA24 (GTEx)",
    "Brain_Caudate_basal_ganglia"           = "Brain - Caudate basal ganglia (GTEx)",
    "Brain_Cerebellar_Hemisphere"           = "Brain - Cerebellar hemisphere (GTEx)",
    "Brain_Cerebellum"                      = "Brain - Cerebellum (GTEx)",
    "Brain_Cortex"                          = "Brain - Cortex (GTEx)",
    "Brain_Frontal_Cortex_BA9"              = "Brain - Frontal cortex BA9 (GTEx)",
    "Brain_Hippocampus"                     = "Brain - Hippocampus (GTEx)",
    "Brain_Hypothalamus"                    = "Brain - Hypothalamus (GTEx)",
    "Brain_Nucleus_accumbens_basal_ganglia" = "Brain - Nucleus accumbens basal ganglia (GTEx)",
    "Brain_Putamen_basal_ganglia"           = "Brain - Putamen basal ganglia (GTEx)",
    "Brain_Spinal_cord_cervical_c-1"        = "Brain - Spinal cord cervical c-1 (GTEx)",
    "Brain_Substantia_nigra"                = "Brain - Substantia nigra (GTEx)",
    "Breast_Mammary_Tissue"                 = "Breast - Mammary tissue (GTEx)",
    "Cells_EBV-transformed_lymphocytes"     = "Cells - EBV-transformed lymphocytes (GTEx)",
    "Colon_Sigmoid"                         = "Colon - Sigmoid (GTEx)",
    "Colon_Transverse"                      = "Colon - Transverse (GTEx)",
    "Esophagus_Gastroesophageal_Junction"   = "Esophagus - Gastroesophageal junction (GTEx)",
    "Esophagus_Mucosa"                      = "Esophagus - Mucosa (GTEx)",
    "Esophagus_Muscularis"                  = "Esophagus - Muscularis (GTEx)",
    "Heart_Atrial_Appendage"                = "Heart - Atrial appendage (GTEx)",
    "Heart_Left_Ventricle"                  = "Heart - Left ventricle (GTEx)",
    "Liver"                                 = "Liver (GTEx)",
    "Lung"                                  = "Lung (GTEx)",
    "Minor_Salivary_Gland"                  = "Minor salivary gland (GTEx)",
    "Muscle_Skeletal"                       = "Muscle - Skeletal (GTEx)",
    "Nerve_Tibial"                          = "Nerve - Tibial (GTEx)",
    "Ovary"                                 = "Ovary (GTEx)",
    "Pancreas"                              = "Pancreas (GTEx)",
    "Pituitary"                             = "Pituitary (GTEx)",
    "Prostate"                              = "Prostate (GTEx)",
    "Skin_Not_Sun_Exposed_Suprapubic"       = "Skin - Not sun exposed suprapubic (GTEx)",
    "Skin_Sun_Exposed_Lower_leg"            = "Skin - Sun exposed lower leg (GTEx)",
    "Small_Intestine_Terminal_Ileum"        = "Small intestine - Terminal ileum (GTEx)",
    "Spleen"                                = "Spleen (GTEx)",
    "Stomach"                               = "Stomach (GTEx)",
    "Testis"                                = "Testis (GTEx)",
    "Thyroid"                               = "Thyroid (GTEx)",
    "Uterus"                                = "Uterus (GTEx)",
    "Vagina"                                = "Vagina (GTEx)",
    "Whole_Blood"                           = "Blood (GTEx)",
    # Non-GTEx FUSION panels
    "CMC.BRAIN.RNASEQ"                      = "Brain - DLPFC (CMC)",
    "CMC.BRAIN.RNASEQ_SPLICING"             = "Brain - DLPFC - Splice (CMC)",
    "METSIM.ADIPOSE.RNASEQ"                 = "Adipose (METSIM)",
    "NTR.BLOOD.RNAARR"                      = "Blood (NTR)",
    "YFS.BLOOD.RNAARR"                      = "Blood (YFS)",
    "psychencode"                           = "Brain - DLPFC (PsychENCODE)",
    "kcl_brainbank_motor_cortex"            = "Brain - Motor cortex (KCL Brain Bank)",
    "FETAL.BRAIN.RNASEQ"                    = "Brain - Fetal (Bray & Pain)",
    "CMC.BRAIN.HERV"                        = "Brain - DLPFC HERVs (CMC)"
  )

  mapped <- unname(panel_map[x])
  # Fall back to the original name for any unknown panel; leave pre-existing
  # NAs in x untouched.
  fallback <- is.na(mapped) & !is.na(x)
  mapped[fallback] <- x[fallback]
  mapped
}

read_fusion_exp<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)

  # Framework-ingested TWAS panels (registry `ingest` block) selected by their
  # config_flag, plus the registry feature_type map (for HERV id handling). Keeps
  # this function registry-driven so a new FUSION panel needs no edit here.
  .reg <- tryCatch(load_panel_registry(
            file.path(getOption('pipeline_dir'), 'panels', 'registry.yaml')),
            error = function(e) NULL)
  .adapter_twas <- character(0)
  .herv_panels  <- 'CMC.BRAIN.HERV'   # always HERV; registry adds any others
  if(!is.null(.reg)){
    fm <- registry_scalar_map(.reg, 'feature_type')
    .herv_panels <- names(fm)[fm == 'HERV']
    for(e in .reg){
      ing <- e$ingest
      if(!is.null(ing) && ('TWAS' %in% unlist(e$analysis))){
        fl <- read_param(config = config, param = ing$config_flag, return_obj = F)
        if(!is.na(fl) && fl == "T") .adapter_twas <- c(.adapter_twas, e$id)
      }
    }
  }

  # Check whether TWAS was performed
  twas_panel_psychencode_logical<-read_param(config = config, param = 'twas_panel_psychencode', return_obj = F) == "T"
  twas_panel_fusion_logical<-read_param(config = config, param = 'twas_panel_fusion', return_obj = F) == "T"
  twas_panel_fetal_brain_logical<-read_param(config = config, param = 'twas_panel_fetal_brain', return_obj = F) == "T"
  twas_panel_herv_logical<-read_param(config = config, param = 'twas_panel_herv', return_obj = F) == "T"
  twas_logical<-any(twas_panel_psychencode_logical, twas_panel_fusion_logical,
                    twas_panel_fetal_brain_logical, twas_panel_herv_logical,
                    length(.adapter_twas) > 0)

  dat<-NULL

  if(twas_logical){

    dat<-list()

    # Identify TWAS panels included
    gtex_weights <- read_param(config = config, param = 'gtex_weights', return_obj = F)
    non_gtex_weights <- read_param(config = config, param = 'non_gtex_weights', return_obj = F)

    twas_weights<-c(gtex_weights, non_gtex_weights)

    if(twas_panel_psychencode_logical){
        twas_weights<-c(twas_weights, 'psychencode')
    }
    if(twas_panel_fetal_brain_logical){
        twas_weights<-c(twas_weights, 'FETAL.BRAIN.RNASEQ')
    }
    if(twas_panel_herv_logical){
        twas_weights<-c(twas_weights, 'CMC.BRAIN.HERV')
    }
    # Framework-ingested TWAS panels selected via the registry (computed above).
    twas_weights<-unique(c(twas_weights, .adapter_twas))

    external_weights_flag <- read_param(config = config, param = 'external_weights', return_obj = F)
    if(external_weights_flag == "T"){
        external_weights_pos_path <- read_param(config = config, param = 'external_weights_pos_path', return_obj = F)
        external_weights <- gsub('.pos','',basename(external_weights_pos_path))
        twas_weights<-c(twas_weights, external_weights)
    }

    # Create table of TWAS panels included
    dat$panels<-NULL
    for(i in twas_weights){
        pos<-fread(paste0(resdir, '/data/fusion_snp_weights/',i,'/',i,'.pos'))
        dat$panels<-rbind(dat$panels, data.frame( Type='Expression',
                                                  Software='FUSION',
                                                  Panel=i,
                                                  N_indiv=median(pos$N),
                                                  N_gene=nrow(pos)))
    }

    # Update panel names to be easier to read
    dat$panels$Panel<-tidy_panel_names(dat$panels$Panel)

    # Read in TWAS results. TWAS is EUR-only (EUR-trained eQTL weights); for a
    # non-EUR GWAS the result is absent, so skip rather than error.
    twas_res_path<-paste0(outdir,'/results/',gwas,'/twas/',gwas,'_twas_GW_clean.txt.gz')
    if(!file.exists(twas_res_path)) return(NULL)
    dat$res<-fread(twas_res_path)
    dat$res$FILE<-NULL
    dat$res$MODEL<-NULL
    dat$res<-dat$res[!is.na(dat$res$TWAS.Z),]

    # Calculate P accounting for multiple testing. All FUSION expression panels
    # (including HERV) are pooled into a single BH correction, matching
    # combine_twas.R, since they are presented together in the viewer. When the
    # HERV panel is absent this equals the previous gene-only pool. PANEL is
    # still the raw id here (tidied below).
    dat$res$TWAS.P.FDR<-p.adjust(dat$res$TWAS.P, method='fdr')
    # HERV features have no gene symbol; surface the HERV id as the Gene Symbol
    # so the viewer (which labels TWAS points by symbol) shows it. Which panels
    # are HERV comes from the registry feature_type (.herv_panels), so any HERV
    # panel is handled, not just one hard-coded id.
    is_herv_feat<-dat$res$PANEL %in% .herv_panels
    dat$res$external_gene_name[is_herv_feat]<-dat$res$ensembl_gene_id[is_herv_feat]
    dat$res<-dat$res[,c('CHR','P0','P1','ensembl_gene_id','external_gene_name','PANEL','TWAS.Z','TWAS.P','TWAS.P.FDR','COLOC.PP3','COLOC.PP4'), with=T]
    names(dat$res)[names(dat$res) == 'ensembl_gene_id']<-'Ensembl ID'
    names(dat$res)[names(dat$res) == 'external_gene_name']<-'Gene Symbol'
    dat$res$COLOC_logical<-(dat$res$COLOC.PP4-dat$res$COLOC.PP3)/dat$res$COLOC.PP4 > 0.8

    dat$res<-dat$res[order(dat$res$CHR, dat$res$P0),]

    dat$res$PANEL<-tidy_panel_names(dat$res$PANEL)

  }

  return(dat)
}

# Read in PWAS results
read_pwas<-function(outdir, gwas, panel){
  pwas_all<-NULL
  for(panel_i in panel){

    pwas_files<-list.files(path=paste0(outdir,'/results/',gwas,'/pwas/',panel_i,'/'), pattern=paste0(gwas,'_pwas_',panel_i,'_chr'))

    pwas<-NULL
    for(i in pwas_files){
      pwas<-rbind(pwas, fread(paste0(outdir,'/results/',gwas,'/pwas/',panel_i,'/',i)))
    }

    pwas$PANEL<-NULL

    if(panel_i == 'rosmap'){
      pwas$PANEL<-"Brain - DLPFC (ROSMAP)"
    }
    if(panel_i == 'banner'){
      pwas$PANEL<-"Brain - DLPFC (Banner)"
    }

    pwas_all<-rbind(pwas_all, pwas)
  }

  # PWAS is EUR-only; for a non-EUR GWAS no per-chromosome files exist -> skip.
  if(is.null(pwas_all)) return(NULL)

  pwas_all<-pwas_all[!is.na(pwas_all$TWAS.P),]
  pwas_all$TWAS.P.FDR<-p.adjust(pwas_all$TWAS.P, method = 'fdr')
  pwas_all$`Ensembl ID`<-gsub('\\..*','',pwas_all$ID)
  pwas_all$`Gene Symbol`<-gsub('.*\\.','',pwas_all$ID)
  pwas_all<-pwas_all[,c('PANEL','CHR','P0','P1','Ensembl ID','Gene Symbol','TWAS.Z','TWAS.P','TWAS.P.FDR','COLOC.PP3','COLOC.PP4'), with=T]
  pwas_all$COLOC_logical<-(pwas_all$COLOC.PP4-pwas_all$COLOC.PP3)/pwas_all$COLOC.PP4 > 0.8
  pwas_all<-pwas_all[order(pwas_all$CHR, pwas_all$P0),]
  names(pwas_all)<-gsub('TWAS','pwas_all',names(pwas_all))

  return(pwas_all)
}

# A reference panel's N (individuals) for the packaged panels tables, from the
# panel registry - the single source of truth shared with the docs website and
# the web app (sample_size, or sample_size_by_analysis[[analysis]]).
.panel_n <- function(id, analysis) {
  reg <- tryCatch(load_panel_registry(
           file.path(getOption('pipeline_dir'), 'panels', 'registry.yaml')),
           error = function(e) NULL)
  registry_sample_size(reg, id, analysis)
}

read_fusion_protein<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  pwas_panel_rosmap_logical<-read_param(config = config, param = 'pwas_panel_rosmap', return_obj = F) == "T"
  pwas_panel_banner_logical<-read_param(config = config, param = 'pwas_panel_banner', return_obj = F) == "T"

  dat<-NULL

  if(any(pwas_panel_rosmap_logical, pwas_panel_banner_logical)){

    dat<-list()

    # List panel information
    if(pwas_panel_rosmap_logical){
      dat$panels<-rbind(dat$panels, data.frame(Type='Protein',
                                                                    Software='FUSION',
                                                                    Panel="Brain - DLPFC (ROSMAP)",
                                                                    N_indiv=.panel_n('rosmap', 'PWAS'),
                                                                    N_gene=1477))
    }

    if(pwas_panel_banner_logical){
      dat$panels<-rbind(dat$panels, data.frame(Type='Protein',
                                                                    Software='FUSION',
                                                                    Panel="Brain - DLPFC (Banner)",
                                                                    N_indiv=.panel_n('banner', 'PWAS'),
                                                                    N_gene=1148))
    }

    # Read in the results from each PANEL
    panels<-NULL
    if(pwas_panel_rosmap_logical){
      panels<-c(panels,'rosmap')
    }
    if(pwas_panel_banner_logical){
      panels<-c(panels,'banner')
    }

    pwas<-read_pwas(outdir=outdir, gwas=gwas, panel=panels)

    dat$results<-pwas
  }

  return(dat)
}

read_smr_exp<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  # Check whether SMR with expression data was performed
  smr_expression_panel_psychencode_logical<-read_param(config = config, param = 'smr_expression_panel_psychencode', return_obj = F) == "T"

  smr_expression_panel_metabrain_basalganglia_logical<-read_param(config = config, param = 'smr_expression_panel_metabrain_basalganglia', return_obj = F) == "T"
  smr_expression_panel_metabrain_cerebellum_logical<-read_param(config = config, param = 'smr_expression_panel_metabrain_cerebellum', return_obj = F) == "T"
  smr_expression_panel_metabrain_cortex_logical<-read_param(config = config, param = 'smr_expression_panel_metabrain_cortex', return_obj = F) == "T"
  smr_expression_panel_metabrain_hippocampus_logical<-read_param(config = config, param = 'smr_expression_panel_metabrain_hippocampus', return_obj = F) == "T"
  smr_expression_panel_metabrain_spinalcord_logical<-read_param(config = config, param = 'smr_expression_panel_metabrain_spinalcord', return_obj = F) == "T"

  smr_expression_panel_eqtlgen_logical<-read_param(config = config, param = 'smr_expression_panel_eqtlgen', return_obj = F) == "T"

  metabrain_logical<-any(smr_expression_panel_metabrain_basalganglia_logical,
                          smr_expression_panel_metabrain_cerebellum_logical,
                          smr_expression_panel_metabrain_cortex_logical,
                          smr_expression_panel_metabrain_hippocampus_logical,
                          smr_expression_panel_metabrain_spinalcord_logical)

  # Framework-built SMR expression panels (registry ingest.adapter
  # qtl_sumstats_besd) selected by their config_flag. Registry-driven: a new
  # panel needs no edit here. PANEL = display_name (the ancestry-tag join key).
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)
  .reg <- tryCatch(load_panel_registry(
            file.path(getOption('pipeline_dir'), 'panels', 'registry.yaml')),
            error = function(e) NULL)
  .adapter_smr <- list()
  for(e in .reg){
    ing <- e$ingest
    if(!is.null(ing) && identical(ing$adapter, 'qtl_sumstats_besd') &&
       ('SMR' %in% unlist(e$analysis)) && !identical(e$feature_type, 'protein')){
      fl <- read_param(config = config, param = ing$config_flag, return_obj = F)
      if(!is.na(fl) && fl == "T") .adapter_smr[[e$id]] <- e
    }
  }

  smr_expression_logical<-any(smr_expression_panel_psychencode_logical,
                          metabrain_logical,
                          smr_expression_panel_eqtlgen_logical,
                          length(.adapter_smr) > 0)

  panels<-NULL
  res<-NULL

  if(smr_expression_logical){
    # Create a table listing SMR panels
    panels<-NULL

    if(smr_expression_panel_psychencode_logical){
      panels<-rbind(panels, data.frame(Type='Expression',
                                                                    Software='SMR',
                                                                    Panel="Brain - DLPFC (PsychENCODE)",
                                                                    N_indiv=.panel_n('psychencode', 'SMR'),
                                                                    N_gene=24560))
    }

    if(smr_expression_panel_metabrain_basalganglia_logical){
      panels<-rbind(panels, data.frame(Type='Expression',
                                                                    Software='SMR',
                                                                    Panel="Brain - Basalganglia (MetaBrain)",
                                                                    N_indiv=.panel_n('metabrain_basalganglia', 'SMR'),
                                                                    N_gene=18406))
    }

    if(smr_expression_panel_metabrain_cerebellum_logical){
      panels<-rbind(panels, data.frame(Type='Expression',
                                                                    Software='SMR',
                                                                    Panel="Brain - Cerebellum (MetaBrain)",
                                                                    N_indiv=.panel_n('metabrain_cerebellum', 'SMR'),
                                                                    N_gene=18417))
    }

    if(smr_expression_panel_metabrain_cortex_logical){
      panels<-rbind(panels, data.frame(Type='Expression',
                                                                    Software='SMR',
                                                                    Panel="Brain - Cortex (MetaBrain)",
                                                                    N_indiv=.panel_n('metabrain_cortex', 'SMR'),
                                                                    N_gene=18414))
    }

    if(smr_expression_panel_metabrain_hippocampus_logical){
      panels<-rbind(panels, data.frame(Type='Expression',
                                                                    Software='SMR',
                                                                    Panel="Brain - Hippocampus (MetaBrain)",
                                                                    N_indiv=.panel_n('metabrain_hippocampus', 'SMR'),
                                                                    N_gene=18406))
    }

    if(smr_expression_panel_metabrain_spinalcord_logical){
      panels<-rbind(panels, data.frame(Type='Expression',
                                                                    Software='SMR',
                                                                    Panel="Brain - Spinalcord (MetaBrain)",
                                                                    N_indiv=.panel_n('metabrain_spinalcord', 'SMR'),
                                                                    N_gene=18417))
    }

    if(smr_expression_panel_eqtlgen_logical){
      panels<-rbind(panels, data.frame(Type='Expression',
                                                                    Software='SMR',
                                                                    Panel="Blood (eQTLGen)",
                                                                    N_indiv=.panel_n('eqtlgen', 'SMR'),
                                                                    N_gene=19250))
    }

    for(e in .adapter_smr){
      # N_gene = probes in the built BESD (from the panel QC report).
      qc_path <- file.path(resdir, 'data', 'smr_panels', e$id, paste0(e$id, '.qc.json'))
      n_gene <- if(file.exists(qc_path)) jsonlite::read_json(qc_path)$probes$n_in_besd else NA
      panels<-rbind(panels, data.frame(Type='Expression',
                                       Software='SMR',
                                       Panel=e$display_name,
                                       N_indiv=.panel_n(e$id, 'SMR'),
                                       N_gene=n_gene))
    }

    # Read in the results
    res<-NULL

    if(smr_expression_panel_psychencode_logical){

      smr_psychencode_files<-list.files(path=paste0(outdir,'/results/',gwas,'/smr/psychencode/'), pattern=paste0(gwas,'_smr_psychencode_chr'))
      smr_psychencode_files<-smr_psychencode_files[grepl('.smr$', smr_psychencode_files)]

      smr_psychencode<-NULL
      for(i in smr_psychencode_files){
        smr_psychencode<-rbind(smr_psychencode, fread(paste0(outdir,'/results/',gwas,'/smr/psychencode/',i)))
      }

      # SMR is EUR-only; for a non-EUR GWAS there are no per-chr files -> skip.
      if(!is.null(smr_psychencode)){
      smr_psychencode_tmp<-smr_psychencode

      smr_psychencode_tmp$PANEL<-"Brain - DLPFC (PsychENCODE)"

      smr_psychencode_tmp<-smr_psychencode_tmp[,c('PANEL','ProbeChr','Probe_bp','probeID','Gene','b_SMR','se_SMR','p_SMR','p_HEIDI'), with=T]

      names(smr_psychencode_tmp)<-c('PANEL','CHR','BP','Ensembl ID','Gene Symbol','b_SMR','se_SMR','p_SMR','p_HEIDI')

      res<-rbind(res, smr_psychencode_tmp)
      }
    }

    if(smr_expression_panel_eqtlgen_logical && file.exists(paste0(outdir,'/results/',gwas,'/smr/eqtlgen/',gwas,'_smr_eqtlgen_GW.txt.gz'))){

      smr_eqtlgen<-fread(paste0(outdir,'/results/',gwas,'/smr/eqtlgen/',gwas,'_smr_eqtlgen_GW.txt.gz'))

      smr_eqtlgen_tmp<-smr_eqtlgen

      smr_eqtlgen_tmp$PANEL<-'Blood (eQTLGen)'

      smr_eqtlgen_tmp<-smr_eqtlgen_tmp[,c('PANEL','ProbeChr','Probe_bp','probeID','external_gene_name','b_SMR','se_SMR','p_SMR','p_HEIDI'), with=T]

      names(smr_eqtlgen_tmp)<-c('PANEL','CHR','BP','Ensembl ID','Gene Symbol','b_SMR','se_SMR','p_SMR','p_HEIDI')

      res<-rbind(res, smr_eqtlgen_tmp)

    }

    if(metabrain_logical){
      # SMR is EUR-only; for a non-EUR GWAS the output is absent -> skip.
      smr_metabrain_path<-paste0(outdir,'/results/',gwas,'/smr/metabrain/',gwas,'_smr_metabrain_GW.txt.gz')
      if(file.exists(smr_metabrain_path)){

      smr_metabrain_all<-fread(smr_metabrain_path)

      smr_metabrain_tmp<-smr_metabrain_all

      smr_metabrain_tmp$PANEL<-paste0('Brain - ', smr_metabrain_tmp$PANEL, " (MetaBrain)")

      smr_metabrain_tmp$probeID<-gsub('\\..*','',smr_metabrain_tmp$probeID)

      smr_metabrain_tmp<-smr_metabrain_tmp[,c('PANEL','ProbeChr','Probe_bp','probeID','external_gene_name','b_SMR','se_SMR','p_SMR','p_HEIDI'), with=T]

      names(smr_metabrain_tmp)<-c('PANEL','CHR','BP','Ensembl ID','Gene Symbol','b_SMR','se_SMR','p_SMR','p_HEIDI')

      res<-rbind(res, smr_metabrain_tmp)

      }
    }

    for(e in .adapter_smr){
      d <- file.path(outdir, 'results', gwas, 'smr', 'registry', e$id)
      fs <- list.files(d, pattern = paste0('^', gwas, '_smr_', e$id, '_chr[0-9]+\\.smr$'), full.names = TRUE)
      smr_reg <- rbindlist(lapply(fs, fread), fill = TRUE)
      if(nrow(smr_reg) > 0){
        smr_reg$PANEL <- e$display_name
        smr_reg$probeID <- gsub('\\..*', '', smr_reg$probeID)
        smr_reg <- smr_reg[, c('PANEL','ProbeChr','Probe_bp','probeID','Gene','b_SMR','se_SMR','p_SMR','p_HEIDI'), with=F]
        names(smr_reg) <- c('PANEL','CHR','BP','Ensembl ID','Gene Symbol','b_SMR','se_SMR','p_SMR','p_HEIDI')
        res <- rbind(res, smr_reg)
      }
    }

    # Adjust for multiple testing (only if any panel produced results - a non-EUR
    # GWAS skips all SMR panels, leaving res NULL).
    if(!is.null(res) && nrow(res) > 0){
      res$p_SMR.FDR<-p.adjust(res$p_SMR, method='fdr')

      res<-res[,c('PANEL','CHR','BP','Ensembl ID','Gene Symbol','b_SMR','se_SMR','p_SMR','p_SMR.FDR','p_HEIDI'), with=T]

      res<-res[order(res$CHR, res$BP),]
    }

  }

  return(list(panels=panels,
              results=res))

}


read_smr_protein<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'smr_protein_panel_rosmap', return_obj = F) == "T"){
    # SMR is EUR-only; for a non-EUR GWAS the output is absent -> skip.
    if(!file.exists(paste0(outdir,'/results/',gwas,'/smr/rosmap/',gwas,'_smr_rosmap_GW.txt.gz'))) return(NULL)
    # Insert panel information
    dat$panels<-data.frame( Type='Protein',
                            Software='SMR',
                            Panel='Brain - DLPFC (ROSMAP)',
                            N_indiv=.panel_n('rosmap', 'SMR'),
                            N_gene=7809)

    # Insert results
    dat$results<-fread(paste0(outdir,'/results/',gwas,'/smr/rosmap/',gwas,'_smr_rosmap_GW.txt.gz'))

    dat$results$p_SMR.FDR<-p.adjust(dat$results$p_SMR, method = 'fdr')
    dat$results<-dat$results[,c('ProbeChr','Probe_bp','ensembl_gene_id','external_gene_name','b_SMR','se_SMR','p_SMR','p_SMR.FDR','p_HEIDI'), with=T]

    names(dat$results)<-c('CHR','BP','Ensembl ID','Gene Symbol','b_SMR','se_SMR','p_SMR','p_SMR.FDR','p_HEIDI')

    dat$results$PANEL<-"Brain - DLPFC (ROSMAP)"

    dat$results<-dat$results[order(dat$results$CHR, dat$results$BP),]

  }

  return(dat)
}

read_magma_gene<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'magma_gene', return_obj = F) == "T"){
    # MAGMA is EUR-only; for a non-EUR GWAS the output is absent -> skip.
    magma_gene_path<-paste0(outdir,'/results/',gwas,'/magma/magma_gene_level.clean.csv')
    if(!file.exists(magma_gene_path)) return(NULL)
    dat<-fread(magma_gene_path)
    dat$P.FDR<-p.adjust(dat$P, method = 'fdr')
    dat<-dat[order(dat$CHR, dat$START),]
  }

  return(dat)
}

identify_nearest<-function(x){
  # A GWAS with no genome-wide-significant clumps writes a header-only
  # clump.clean.csv, so fread types the empty NearestGene column as logical(0)
  # (not character) - guard against that (and NULL/NA) before strsplit, which
  # errors on a non-character argument. Coerce so a real character column is
  # unaffected.
  x <- as.character(x)
  x <- x[!is.na(x)]
  if(length(x) > 0){
    # Identify genes containing lead SNP (Some are within multiple genes)
    nearest_list<-unlist(strsplit(x,','))
    nearest_list<-nearest_list[!grepl("kb", nearest_list)]
    nearest_list<-gsub(' ','',nearest_list)

    # Identify nearest genes
    nearest_list_2<-gsub(' .*','',gsub(',.*','',x))

    nearest<-unique(c(nearest_list,nearest_list_2))
    nearest<-nearest[nearest != 'None']
  } else{
    nearest<-NULL
  }

  return(nearest)
}


read_twas_gsea_drug<-function(config, gwas, mode = 'directional'){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)

  dat<-NULL

  flag_param <- if(mode == 'nondirectional') 'twas_gsea_drugtargetor_nondirectional' else 'twas_gsea_drugtargetor'
  suffix <- if(mode == 'nondirectional') '_nondir' else ''

  if(read_param(config = config, param = flag_param, return_obj = F) == "T"){

    atc<-fread(paste0(resdir, '/data/atc/atc_20220201.txt'), sep='!')
    names(atc)<-c('Code','Name')
    atc$Name<-tolower(atc$Name)

    atc_labels<-atc[nchar(atc$Code) == 4,]

    # TWAS is EUR-only; the weights list is absent for a non-EUR GWAS -> skip.
    weights_path<-paste0(outdir,'/results/',gwas,'/twas/list_of_weights.txt')
    if(!file.exists(weights_path)) return(NULL)
    weights<-scan(weights_path, what=character(), quiet=TRUE)
    weights<-weights[!grepl('SPLIC',weights)]

    dat<-NULL
    for(i in weights){
      f<-paste0(outdir,'/results/',gwas,'/twas/drugtargetor/twas_gsea_drugtargetor',suffix,'_',i,'.competitive.clean.csv')
      if(!file.exists(f)) next
      res<-fread(f)
      res$Panel<-i
      dat<-rbind(dat, res)
    }
    if(is.null(dat)) return(NULL)

    dat$P.FDR<-p.adjust(dat$P, method='fdr')

    dat$NAME<-paste(toupper(substr(dat$NAME, 1, 1)), substr(dat$NAME, 2, nchar(dat$NAME)), sep="")
    dat$NAME<-gsub('\\.',' ',dat$NAME)

    # Format ATC codes and insert ATC descriptions
    tmp<-lapply(strsplit(dat$ATC, '\\.'), function(x) substr(x, 1, 4))
    tmp2<-lapply(tmp, insert_atc_desc, atc_labels)
    dat$ATC_code<-unlist(lapply(tmp, function(x) paste0(x, collapse=';')))
    dat$ATC_desc<-unlist(lapply(tmp2, function(x) paste0(x, collapse=';')))

    dat<-dat[order(dat$P),]

    dat$Panel<-tidy_panel_names(dat$Panel)

    # Backward-compat synthesis: older CSVs do not carry Direction and
    # Reversal_Z. Reconstruct them from existing columns using the same
    # recipe as the format script.
    if(!('Direction' %in% names(dat))){
      if(mode == 'directional'){
        dat$Direction <- ifelse(dat$T < 0, 'Opposes disease',
                         ifelse(dat$T > 0, 'Matches disease', NA_character_))
      } else {
        dat$Direction <- NA_character_
      }
    }
    if(!('Reversal_Z' %in% names(dat))){
      if(mode == 'directional'){
        # Drug-level T is signed (T = Estimate/SE). Reversal_Z = -T means
        # positive Reversal_Z when the drug opposes disease (T < 0).
        dat$Reversal_Z <- -dat$T
      } else {
        # Non-directional P is one-sided right-tail; the one-sided Z is
        # qnorm(1-P), always >= 0 for P <= 1.
        dat$Reversal_Z <- qnorm(1 - dat$P)
      }
    }

    dat<-dat[,c("NAME","Panel","N_Mem_Avail","Estimate","SE","P","P.FDR","Direction","Reversal_Z","ATC_code","ATC_desc") , with=F]
    names(dat)<-c('Name','Panel','N Genes','Estimate','SE','P','P.FDR','Direction','Reversal_Z','ATC Code','ATC Description')

    dat$ChEMBL<-paste0('<a href="https://www.ebi.ac.uk/chembl/search_results/',utils::URLencode(as.character(dat$Name), reserved = TRUE),'" target="_blank" rel="noopener noreferrer">Link</a>')

  }
  return(dat)
}

read_twas_gsea_atc<-function(config, gwas, mode = 'directional'){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  flag_param <- if(mode == 'nondirectional') 'twas_gsea_drugtargetor_nondirectional' else 'twas_gsea_drugtargetor'
  suffix <- if(mode == 'nondirectional') '_nondir' else ''

  if(read_param(config = config, param = flag_param, return_obj = F) == "T"){

    # TWAS is EUR-only; the weights list is absent for a non-EUR GWAS -> skip.
    weights_path<-paste0(outdir,'/results/',gwas,'/twas/list_of_weights.txt')
    if(!file.exists(weights_path)) return(NULL)
    weights<-scan(weights_path, what=character(), quiet=TRUE)
    weights<-weights[!grepl('SPLIC',weights)]

    dat<-NULL
    for(i in weights){
      for(lv in c('l2','l3','l4')){
        f<-paste0(outdir,'/results/',gwas,'/twas/drugtargetor/twas_gsea',suffix,'_',i,'_res_atc_',lv,'_res.csv')
        if(!file.exists(f)) next
        res<-fread(f)
        if(nrow(res)==0) next
        res$Panel<-i
        res$Level<-toupper(lv)
        dat<-rbind(dat, res, fill=TRUE)
      }
    }
    if(is.null(dat) || nrow(dat)==0) return(NULL)

    # FDR within each ATC level (pooled across panels), matching the VIF/GLS readers.
    dat[, `P.FDR` := p.adjust(P, method = 'fdr'), by = Level]

    # Backward-compat synthesis: older CSVs do not carry Direction and
    # Reversal_Z. Reconstruct from Estimate sign (the directional ATC Wilcoxon
    # uses the formula form, HL = out - in, so Estimate > 0 = opposes disease).
    if(!('Direction' %in% names(dat))){
      if(mode == 'directional'){
        dat$Direction <- ifelse(dat$Estimate > 0, 'Opposes disease',
                         ifelse(dat$Estimate < 0, 'Matches disease', NA_character_))
      } else {
        dat$Direction <- NA_character_
      }
    }
    if(!('Reversal_Z' %in% names(dat))){
      if(mode == 'directional'){
        # Magnitude is the one-sided Z corresponding to the two-sided Wilcoxon
        # P; sign tracks the Estimate so positive Reversal_Z always agrees
        # with Direction.
        dat$Reversal_Z <- qnorm(1 - dat$P/2) * sign(dat$Estimate)
      } else {
        # Non-directional ATC P is one-sided right-tail (in > out).
        dat$Reversal_Z <- qnorm(1 - dat$P)
      }
    }

    dat<-dat[,c('Panel','Level','ATC','Name','N','Estimate','Class_Median','Non_Class_Median','P','P.FDR','Direction','Reversal_Z'),with=T]
    names(dat)<-c('Panel','Level','ATC Code','ATC Description','N Drugs','Estimate','Class Median T','Non-class Median T','P','P.FDR','Direction','Reversal_Z')

    dat<-dat[order(dat$P),]

    # Update labels
    dat$Panel<-tidy_panel_names(dat$Panel)

  }

  return(dat)
}

# Drug-level GLS ATC-class enrichment for MAGMA (DRUGSETS-style; Bell et al. 2022).
# NON-directional (competitive magnitude) and genome-wide (single MAGMA "panel"),
# so there is no CI and Direction is Enriched/Depleted. Reads the per-level result
# CSVs. Returns NULL if the analysis wasn't run (backward-compat: block absent).
read_magma_atc_gls<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  if(read_param(config = config, param = 'magma_drugtargetor_gls', return_obj = F) != "T") return(NULL)

  dat<-NULL
  for(lv in c('l2','l3','l4')){
    f<-paste0(outdir,'/results/',gwas,'/magma/magma_drug_targetor_gls_',lv,'_res.csv')
    if(!file.exists(f)) next
    res<-fread(f); res$Level<-toupper(lv)
    dat<-rbind(dat, res, fill=TRUE)
  }
  if(is.null(dat) || nrow(dat) == 0) return(NULL)

  dat[, `P.FDR` := p.adjust(P, method = 'fdr'), by = Level]   # FDR within level
  dat$Panel<-'MAGMA'
  dat$Reversal_Z<-dat$T                                       # magnitude Z for the heatmap (non-directional)

  keep<-intersect(c('Panel','Level','Code','Name','N_Drugs','Estimate','SE','T','P','P.FDR','Direction','Reversal_Z'), names(dat))
  dat<-dat[, ..keep]
  setnames(dat, old=c('Code','Name','N_Drugs'),
                new=c('ATC Code','ATC Description','N Drugs'), skip_absent=TRUE)
  dat<-dat[order(dat$P),]
  return(dat)
}

# Drug-level GLS ATC-class enrichment (DRUGSETS-style): valid, directional,
# drug-level (same question as the legacy Wilcoxon). Reads the per-level GLS result
# CSVs and keeps the coefficient + 95% CI. Returns NULL if the analysis wasn't run.
read_twas_gsea_atc_gls<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  if(read_param(config = config, param = 'drug_targetor_atc_gls', return_obj = F) != "T") return(NULL)

  # TWAS is EUR-only; the weights list is absent for a non-EUR GWAS -> skip.
  weights_path<-paste0(outdir,'/results/',gwas,'/twas/list_of_weights.txt')
  if(!file.exists(weights_path)) return(NULL)
  weights<-scan(weights_path, what=character(), quiet=TRUE)
  weights<-weights[!grepl('SPLIC',weights)]

  dat<-NULL
  for(w in weights){
    for(lv in c('l2','l3','l4')){
      f<-paste0(outdir,'/results/',gwas,'/twas/drugtargetor/twas_gsea_drugtargetor_gls_',lv,'_',w,'_res.csv')
      if(!file.exists(f)) next
      res<-fread(f); res$Panel<-w; res$Level<-toupper(lv)
      dat<-rbind(dat, res, fill=TRUE)
    }
  }
  if(is.null(dat) || nrow(dat) == 0) return(NULL)

  dat[, `P.FDR` := p.adjust(P, method = 'fdr'), by = Level]   # cross-panel FDR within level
  dat$Panel<-tidy_panel_names(dat$Panel)

  keep<-intersect(c('Panel','Level','Code','Name','N_Drugs','Estimate','SE','CI_lo','CI_hi','P','P.FDR','Direction','Reversal_Z'), names(dat))
  dat<-dat[, ..keep]
  setnames(dat, old=c('Code','Name','N_Drugs'),
                new=c('ATC Code','ATC Description','N Drugs'), skip_absent=TRUE)
  dat<-dat[order(dat$P),]
  return(dat)
}

# Drug-level VIF-OLS ATC-class enrichment (CAMERA-style): the recommended drug-level
# test. Rides the same config flags as the GLS. Same column vocabulary as the GLS readers.
read_magma_atc_vif<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  if(read_param(config = config, param = 'magma_drugtargetor_gls', return_obj = F) != "T") return(NULL)

  dat<-NULL
  for(lv in c('l2','l3','l4')){
    f<-paste0(outdir,'/results/',gwas,'/magma/magma_drug_targetor_vif_',lv,'_res.csv')
    if(!file.exists(f)) next
    res<-fread(f); res$Level<-toupper(lv)
    dat<-rbind(dat, res, fill=TRUE)
  }
  if(is.null(dat) || nrow(dat) == 0) return(NULL)

  dat[, `P.FDR` := p.adjust(P, method = 'fdr'), by = Level]   # FDR within level
  dat$Panel<-'MAGMA'
  dat$Reversal_Z<-dat$T                                       # magnitude Z for the heatmap (non-directional)

  keep<-intersect(c('Panel','Level','Code','Name','N_Drugs','Estimate','SE','T','P','P.FDR','Direction','Reversal_Z'), names(dat))
  dat<-dat[, ..keep]
  setnames(dat, old=c('Code','Name','N_Drugs'),
                new=c('ATC Code','ATC Description','N Drugs'), skip_absent=TRUE)
  dat<-dat[order(dat$P),]
  return(dat)
}

read_twas_gsea_atc_vif<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  if(read_param(config = config, param = 'drug_targetor_atc_gls', return_obj = F) != "T") return(NULL)

  # TWAS is EUR-only; the weights list is absent for a non-EUR GWAS -> skip.
  weights_path<-paste0(outdir,'/results/',gwas,'/twas/list_of_weights.txt')
  if(!file.exists(weights_path)) return(NULL)
  weights<-scan(weights_path, what=character(), quiet=TRUE)
  weights<-weights[!grepl('SPLIC',weights)]

  dat<-NULL
  for(w in weights){
    for(lv in c('l2','l3','l4')){
      f<-paste0(outdir,'/results/',gwas,'/twas/drugtargetor/twas_gsea_drugtargetor_vif_',lv,'_',w,'_res.csv')
      if(!file.exists(f)) next
      res<-fread(f); res$Panel<-w; res$Level<-toupper(lv)
      dat<-rbind(dat, res, fill=TRUE)
    }
  }
  if(is.null(dat) || nrow(dat) == 0) return(NULL)

  dat[, `P.FDR` := p.adjust(P, method = 'fdr'), by = Level]   # cross-panel FDR within level
  dat$Panel<-tidy_panel_names(dat$Panel)

  keep<-intersect(c('Panel','Level','Code','Name','N_Drugs','Estimate','SE','CI_lo','CI_hi','P','P.FDR','Direction','Reversal_Z'), names(dat))
  dat<-dat[, ..keep]
  setnames(dat, old=c('Code','Name','N_Drugs'),
                new=c('ATC Code','ATC Description','N Drugs'), skip_absent=TRUE)
  dat<-dat[order(dat$P),]
  return(dat)
}

# Per-gene evidence behind the drug/ATC associations (membership, TWAS Z,
# contribution, source/activity provenance) for the Shiny drill-down. One .rds per
# panel produced by drug_targetor_gene_evidence.R; combined across panels here.
read_drug_targetor_evidence<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  if(read_param(config = config, param = 'twas_gsea_drugtargetor', return_obj = F) != "T") return(NULL)

  # TWAS is EUR-only; the weights list is absent for a non-EUR GWAS -> skip.
  weights_path<-paste0(outdir,'/results/',gwas,'/twas/list_of_weights.txt')
  if(!file.exists(weights_path)) return(NULL)
  weights<-scan(weights_path, what=character(), quiet=TRUE)
  weights<-weights[!grepl('SPLIC',weights)]

  drug<-NULL; cls<-NULL; dsum<-NULL; csum<-NULL
  for(w in weights){
    f<-paste0(outdir,'/results/',gwas,'/twas/drugtargetor/twas_gsea_drugtargetor_evidence_',w,'.rds')
    if(!file.exists(f)) next
    ev<-readRDS(f)
    pn<-tidy_panel_names(w)
    if(!is.null(ev$drug_evidence)  && nrow(ev$drug_evidence)){  ev$drug_evidence$Panel<-pn;  drug<-rbind(drug, ev$drug_evidence, fill=TRUE) }
    if(!is.null(ev$class_evidence) && nrow(ev$class_evidence)){ e<-ev$class_evidence; e$Panel<-pn; if('level' %in% names(e)){setnames(e,'level','Level'); e$Level<-toupper(e$Level)}; cls<-rbind(cls, e, fill=TRUE) }
    if(!is.null(ev$drug_summary)   && nrow(ev$drug_summary)){   ev$drug_summary$Panel<-pn;   dsum<-rbind(dsum, ev$drug_summary, fill=TRUE) }
    if(!is.null(ev$class_summary)  && nrow(ev$class_summary)){  s<-ev$class_summary; s$Panel<-pn; if('level' %in% names(s)){setnames(s,'level','Level'); s$Level<-toupper(s$Level)}; csum<-rbind(csum, s, fill=TRUE) }
  }
  if(is.null(drug) && is.null(cls)) return(NULL)
  list(drug=drug, class=cls, drug_summary=dsum, class_summary=csum)
}

# Per-gene evidence behind the MAGMA DrugTargetor drug enrichment: for each drug,
# its target genes with the gene's MAGMA gene-level association (ZSTAT/P), for the
# Shiny drill-down. Computed here at packaging time (no separate rule) from the
# MAGMA gene-level output + the raw drug DB + the gene-location map. Membership is
# binary (target vs not); MAGMA is non-directional, so there is no signed
# contribution (contribution = ZSTAT). Genome-wide (Panel = "MAGMA"). Returns NULL
# if the MAGMA DrugTargetor analysis wasn't run.
read_magma_drug_targetor_evidence<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)
  if(read_param(config = config, param = 'magma_drugtargetor', return_obj = F) != "T") return(NULL)

  gf <- paste0(outdir,'/results/',gwas,'/magma/magma_gene_level.genes.out')
  db_f <- paste0(resdir,'/data/drug_targetor/wholedatabase_for_targetor')
  loc_f <- paste0(resdir,'/data/magma/NCBI37.3.gene.loc')
  if(!file.exists(gf) || !file.exists(db_f) || !file.exists(loc_f)) return(NULL)

  # MAGMA per-gene ZSTAT/P (GENE = Entrez) -> attach gene symbol via the gene-loc map.
  loc <- fread(loc_f, header = FALSE)
  loc <- unique(loc[, .(GENE = as.character(V1), gene = V6)])
  mg <- fread(gf)
  mg[, GENE := as.character(GENE)]
  mg <- merge(mg[, .(GENE, MAGMA.Z = ZSTAT, MAGMA.P = P)], loc, by = 'GENE')
  mg <- unique(mg[is.finite(MAGMA.Z)], by = 'gene')

  # Raw drug->gene targets (symbol), restricted to the gene universe; keep provenance.
  db <- fread(db_f, sep = '\t', header = TRUE)
  db <- db[gene %in% loc$gene]
  db[, drug_name := sub('.*NAME:([^|]+)\\|.*', '\\1', atc)]
  dg <- db[, .(activity = paste(sort(unique(activity_type)), collapse = '; '),
               source   = paste(sort(unique(source)),        collapse = '; ')),
           by = .(drug_name, gene)]

  drug_summary <- dg[, .(n_target = .N), by = drug_name]
  dge <- merge(dg, mg, by = 'gene')                 # MAGMA-scored members only
  if(nrow(dge) == 0) return(NULL)
  dge[, `:=`(membership = 1L, contribution = MAGMA.Z)]
  drug_summary <- merge(drug_summary, dge[, .(n_modelled = .N), by = drug_name],
                        by = 'drug_name', all.x = TRUE)
  drug_summary[is.na(n_modelled), n_modelled := 0L]
  drug_summary[, Panel := 'MAGMA']

  drug <- dge[order(-MAGMA.Z)][, head(.SD, 50L), by = drug_name][
    , .(drug_name, gene, membership, activity, source,
        MAGMA.Z = round(MAGMA.Z, 3), MAGMA.P, contribution = round(contribution, 3))]
  drug[, Panel := 'MAGMA']

  list(drug = drug, drug_summary = drug_summary)
}

read_twas_gsea_cmap_drug<-function(config, gwas){
  # Per-signature CMAP TWAS-GSEA results, one row per
  # (cmap_name x cell_iname x pert_itime x pert_idose x weight panel).
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'twas_gsea_cmap', return_obj = F) == "T"){
    # TWAS is EUR-only; the weights list is absent for a non-EUR GWAS -> skip.
    weights_path<-paste0(outdir,'/results/',gwas,'/twas/list_of_weights.txt')
    if(!file.exists(weights_path)) return(NULL)
    weights<-scan(weights_path, what=character(), quiet=TRUE)
    weights<-weights[!grepl('SPLIC',weights)]

    for(i in weights){
      f <- paste0(outdir,'/results/',gwas,'/twas/cmap/twas_gsea_cmap_',i,'_drug_res.csv')
      if(!file.exists(f)) next
      res<-fread(f)
      dat<-rbind(dat, res, fill = TRUE)
    }
    if(is.null(dat) || nrow(dat) == 0) return(NULL)

    # FDR across all (signature x panel) rows for cross-panel ranking.
    dat[, P.FDR_all := p.adjust(P, method = 'fdr')]
    dat[, Panel := tidy_panel_names(Panel)]
    dat[, Name := paste0(toupper(substr(cmap_name, 1, 1)), substr(cmap_name, 2, nchar(cmap_name)))]
    setorder(dat, P)

    # Backward-compat synthesis from Z (= Estimate/SE): Z > 0 = matches disease,
    # Z < 0 = opposes. Reversal_Z = -Z.
    if(!('Direction' %in% names(dat))){
      dat[, Direction := fifelse(Z < 0, 'Opposes disease',
                          fifelse(Z > 0, 'Matches disease', NA_character_))]
    }
    if(!('Reversal_Z' %in% names(dat))){
      dat[, Reversal_Z := -Z]
    }

    dat <- dat[, .(Name, cmap_name, cell_iname, pert_itime, pert_idose, moa,
                   Panel, N_Mem_Avail, Estimate, SE, Z, P,
                   `P.FDR (per panel)` = P.FDR,
                   P.FDR = P.FDR_all,
                   Direction, Reversal_Z)]
  }
  return(dat)
}

read_twas_gsea_cmap_moa<-function(config, gwas){
  # Per-MOA enrichment of CMAP TWAS-GSEA results.
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'twas_gsea_cmap', return_obj = F) == "T"){
    # TWAS is EUR-only; the weights list is absent for a non-EUR GWAS -> skip.
    weights_path<-paste0(outdir,'/results/',gwas,'/twas/list_of_weights.txt')
    if(!file.exists(weights_path)) return(NULL)
    weights<-scan(weights_path, what=character(), quiet=TRUE)
    weights<-weights[!grepl('SPLIC',weights)]

    for(i in weights){
      f <- paste0(outdir,'/results/',gwas,'/twas/cmap/twas_gsea_cmap_',i,'_moa_res.csv')
      if(!file.exists(f)) next
      res<-fread(f)
      dat<-rbind(dat, res, fill = TRUE)
    }
    if(is.null(dat) || nrow(dat) == 0) return(NULL)

    dat[, P.FDR_all := p.adjust(P, method = 'fdr')]
    dat[, Panel := tidy_panel_names(Panel)]
    setorder(dat, P)

    # Backward-compat synthesis: the MOA Wilcoxon uses the two-vector form
    # (HL = in - out), so Estimate > 0 = matches disease (mimics-enriched MOA),
    # Estimate < 0 = opposes disease. This is the OPPOSITE sign convention
    # from the DrugTargetor ATC Wilcoxon (formula form, HL = out - in).
    if(!('Direction' %in% names(dat))){
      dat[, Direction := fifelse(Estimate < 0, 'Opposes disease',
                          fifelse(Estimate > 0, 'Matches disease', NA_character_))]
    }
    if(!('Reversal_Z' %in% names(dat))){
      # MOA two-vector Wilcoxon: Estimate > 0 = matches disease. Magnitude is
      # the one-sided Z from the two-sided P; sign tracks sign(-Estimate) so
      # positive Reversal_Z = opposes disease.
      dat[, Reversal_Z := qnorm(1 - P/2) * sign(-Estimate)]
    }

    dat <- dat[, .(Panel, MOA, Cell_Line, `N Drugs` = N, Estimate,
                   `Class Median T` = Class_Median,
                   `Non-class Median T` = Non_Class_Median,
                   P, P.FDR = P.FDR_all,
                   Direction, Reversal_Z)]
  }
  return(dat)
}

read_magma_drug<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'magma_drugtargetor', return_obj = F) == "T"){

    atc<-fread(paste0(resdir, '/data/atc/atc_20220201.txt'), sep='!')
    names(atc)<-c('Code','Name')
    atc$Name<-tolower(atc$Name)

    atc_labels<-atc[nchar(atc$Code) == 4,]

    magma_drug_path<-paste0(outdir,'/results/',gwas,'/magma/magma_drug_targetor.clean.csv')
    if(!file.exists(magma_drug_path)) return(NULL)   # MAGMA is EUR-only
    dat<-fread(magma_drug_path)
    dat<-dat[order(dat$P),]
    dat$P.FDR<-p.adjust(dat$P, method='fdr')

    dat$NAME<-paste(toupper(substr(dat$NAME, 1, 1)), substr(dat$NAME, 2, nchar(dat$NAME)), sep="")

    # Format ATC codes and insert ATC descriptions
    tmp<-lapply(strsplit(dat$ATC, ','), function(x) substr(x, 1, 4))
    tmp2<-lapply(tmp, insert_atc_desc, atc_labels)
    dat$ATC_code<-unlist(lapply(tmp, function(x) paste0(x, collapse=';')))
    dat$ATC_desc<-unlist(lapply(tmp2, function(x) paste0(x, collapse=';')))

    dat<-dat[,c("NAME","NGENES","BETA","SE","P","P.FDR",'ATC_code','ATC_desc') , with=F]
    names(dat)<-c('Name','N Genes',"BETA","SE",'P','P.FDR','ATC Code','ATC Description')

    dat$ChEMBL<-paste0('<a href="https://www.ebi.ac.uk/chembl/search_results/',utils::URLencode(as.character(dat$Name), reserved = TRUE),'" target="_blank" rel="noopener noreferrer">Link</a>')

  }

  return(dat)
}

insert_atc_desc <- function(x, replacement_df) {
  idx <- match(x, replacement_df$Code)
  x <- replacement_df$Name[idx]
  return(x)
}

# ---------------------------------------------------------------------------
# Pathway enrichment (MSigDB-style .gmt files, per-primary GWAS)
#
# The pipeline runs MAGMA gene-set analysis and non-directional TWAS-GSEA
# against every *.gmt in pathway_gmt_dir. Cleaned per-gmt CSVs land under
# results/{gwas}/{magma,twas}/pathway/{gmt}/. The bundle reader here pools
# rows across every gmt (and every TWAS panel) and applies BH-FDR once so
# the correction accounts for the full multiple-testing burden.
# ---------------------------------------------------------------------------

read_pathway_magma <- function(config, gwas){
  if (read_param(config = config, param = 'magma_pathway',
                 return_obj = FALSE) != 'T') return(NULL)
  outdir <- read_param(config = config, param = 'outdir', return_obj = FALSE)
  base   <- file.path(outdir, 'results', gwas, 'magma', 'pathway')
  if (!dir.exists(base)) return(NULL)
  gmts <- list.dirs(base, recursive = FALSE, full.names = FALSE)
  if (length(gmts) == 0L) return(NULL)

  rows <- list()
  for (g in gmts) {
    fp <- file.path(base, g, 'magma_pathway.clean.csv')
    if (!file.exists(fp)) next
    d <- fread(fp)
    if (nrow(d) == 0L) next
    d[, Gmt := g]
    rows[[length(rows) + 1L]] <- d
  }
  if (length(rows) == 0L) return(NULL)

  dat <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  # Pooled FDR across every gene set in every gmt for this primary.
  dat[, P.FDR := p.adjust(P, method = 'fdr')]
  setcolorder(dat, c('Name', 'Gmt', 'NGENES', 'BETA', 'SE', 'P', 'P.FDR'))
  setnames(dat, 'NGENES', 'N Genes')
  setorder(dat, P)
  as.data.frame(dat)
}

read_pathway_twas_gsea <- function(config, gwas){
  if (read_param(config = config, param = 'twas_gsea_pathway',
                 return_obj = FALSE) != 'T') return(NULL)
  outdir <- read_param(config = config, param = 'outdir', return_obj = FALSE)
  base   <- file.path(outdir, 'results', gwas, 'twas', 'pathway')
  if (!dir.exists(base)) return(NULL)
  gmts <- list.dirs(base, recursive = FALSE, full.names = FALSE)
  if (length(gmts) == 0L) return(NULL)

  rows <- list()
  for (g in gmts) {
    csvs <- list.files(file.path(base, g),
                       pattern = "^twas_gsea_pathway_nondir_.*\\.clean\\.csv$",
                       full.names = TRUE)
    for (fp in csvs) {
      d <- fread(fp)
      if (nrow(d) == 0L) next
      panel <- sub("\\.clean\\.csv$", "",
                   sub("^twas_gsea_pathway_nondir_", "", basename(fp)))
      d[, Panel := panel]
      d[, Gmt   := g]
      rows[[length(rows) + 1L]] <- d
    }
  }
  if (length(rows) == 0L) return(NULL)

  dat <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  dat[, P.FDR := p.adjust(P, method = 'fdr')]
  # Present tidy Panel labels the same way read_twas_gsea_drug does.
  dat[, Panel := tidy_panel_names(Panel)]
  setcolorder(dat, c('Name', 'Panel', 'Gmt', 'N',
                     'Estimate', 'SE', 'Z', 'P', 'P.FDR'))
  setorder(dat, P)
  as.data.frame(dat)
}

read_gcsc<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'gcsc', return_obj = F) == "T"){

    atc<-fread(paste0(resdir, '/data/atc/atc_20220201.txt'), sep='!')
    names(atc)<-c('Code','Name')
    atc$Name<-tolower(atc$Name)

    atc_labels<-atc[nchar(atc$Code) == 4,]

    gcsc_path<-paste0(outdir,'/results/',gwas,'/gcsc/',gwas,'_drugtargetor_gcsc_res.txt')
    if(!file.exists(gcsc_path)) return(NULL)   # GCSC rides FUSION (EUR-only)
    dat<-fread(gcsc_path)
    dat$Drug<-paste(toupper(substr(dat$Drug, 1, 1)), substr(dat$Drug, 2, nchar(dat$Drug)), sep="")

    dat<-dat[order(dat$P),]
    dat$P.FDR<-p.adjust(dat$P, method='fdr')

    # Format ATC codes and insert ATC descriptions
    tmp<-lapply(strsplit(dat$ATC, '_'), function(x) substr(x, 1, 4))
    tmp2<-lapply(tmp, insert_atc_desc, atc_labels)
    dat$ATC_code<-unlist(lapply(tmp, function(x) paste0(x, collapse=';')))
    dat$ATC_desc<-unlist(lapply(tmp2, function(x) paste0(x, collapse=';')))

    dat$Z<--qnorm(dat$P/2)
    dat$Z<-dat$Z*sign(dat$Enrichment)

    dat<-dat[,c("Drug","Enrichment","SE","Z","P","P.FDR",'ATC_code','ATC_desc') , with=F]
    names(dat)<-c('Name',"Enrichment","SE","Z","P","P.FDR",'ATC Code','ATC Description')

    dat$ChEMBL<-paste0('<a href="https://www.ebi.ac.uk/chembl/search_results/',utils::URLencode(as.character(dat$Name), reserved = TRUE),'" target="_blank" rel="noopener noreferrer">Link</a>')
  }
  return(dat)
}

read_magma_drug_atc<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'magma_drugtargetor', return_obj = F) == "T"){

    for(lv in c('l2','l3','l4')){
      p<-paste0(outdir,'/results/',gwas,'/magma/magma_drug_targetor_atc_',lv,'_res.csv')
      if(!file.exists(p)) next
      d<-fread(p)
      if(nrow(d)==0) next
      d$Level<-toupper(lv)
      dat<-rbind(dat, d, fill=TRUE)
    }
    if(is.null(dat) || nrow(dat)==0) return(NULL)   # MAGMA is EUR-only

    dat[, `P.FDR` := p.adjust(P, method = 'fdr'), by = Level]   # FDR within each ATC level

    dat<-dat[,c("ATC","Level","N","P","P.FDR","Name"), with=F]
    names(dat)<-c("ATC Code","Level","N Drugs","P","P.FDR","ATC Description")

    dat<-dat[order(dat$P),]

  }
  return(dat)
}

read_gcsc_atc<-function(config, gwas){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'gcsc', return_obj = F) == "T"){

    gcsc_atc_path<-paste0(outdir,'/results/',gwas,'/gcsc/',gwas,'_drugtargetor_gcsc_res_atc.csv')
    if(!file.exists(gcsc_atc_path)) return(NULL)   # GCSC rides FUSION (EUR-only)
    dat<-fread(gcsc_atc_path)

    dat$P.FDR<-p.adjust(dat$P, method = 'fdr')

    dat<-dat[,c("ATC","N","P","P.FDR","Name"), with=F]
    names(dat)<-c("ATC Code","N Drugs","P","P.FDR","ATC Description")

    dat<-dat[order(dat$P),]

  }
  return(dat)
}

read_magma_tissue<-function(config, gwas, type){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)

  dat<-NULL

  if(read_param(config = config, param = 'tissue_magma', return_obj = F) == "T"){
    dat<-list()

    if(type == 'specific'){

      # Tissue-specificity MAGMA is EUR-only; for a non-EUR GWAS the output is
      # absent, so skip rather than error (grep on a missing file).
      gsa_out_path<-paste0(outdir,"/results/",gwas,'/magma/magma_tissue_spec.gsa.out')
      if(!file.exists(gsa_out_path)) return(NULL)

      # Read in the MAGMA gene property enrichment results
      property_enrich<-fread(cmd=paste0("grep -v '^#' ",gsa_out_path))

      # Insert FULL_NAME column if not present
      if(all(names(property_enrich) != 'FULL_NAME')){
          property_enrich$FULL_NAME<-property_enrich$VARIABLE
      }

      # Calculate FDR-corrected p-value
      property_enrich$P.FDR<-p.adjust(property_enrich$P, method = 'fdr')

      # Read in the tissue names
      tissue_groups<-fread(paste0(resdir, '/data/gtex/Tissue_labels.tsv'))

      # Insert original tissue names
      property_enrich<-merge(property_enrich, tissue_groups, by.x='FULL_NAME', by.y='new')

      # Remove unwanted columns
      property_enrich<-property_enrich[, c('Tissue','NGENES','BETA','SE','P','P.FDR'), with=F]
      names(property_enrich)<-c('Tissue','N Gene','BETA','SE','P','P.FDR')

      dat$res<-property_enrich

      # Read in list of retained tissues (file is only written when >=1
      # tissue is FDR-significant; treat absence as "no retained tissues")
      indep_file<-paste0(outdir,"/results/",gwas,'/magma/magma_tissue_conditional.indep.txt')
      if(file.exists(indep_file)){
        property_keep<-fread(indep_file, header=F)$V1
        property_keep<-tissue_groups$Tissue[tissue_groups$new %in% property_keep]
      } else {
        property_keep<-character(0)
      }

      dat$keep<-property_keep

    }
  }
  return(dat)
}

# BrainSpan developmental gene-property enrichment (type = 'stage' | 'age').
# Returns list(res = data.table(Label, Order, N Gene, BETA, SE, P, P.FDR), keep = labels
# independent after the conditional analysis), or NULL if not run.
read_magma_brainspan<-function(config, gwas, type){

  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)

  flag <- tryCatch(read_param(config = config, param = 'brainspan_magma', return_obj = F), error = function(e) 'F')
  if(is.null(flag) || length(flag) == 0 || flag != "T") return(NULL)

  gsa_out_path<-paste0(outdir,"/results/",gwas,'/magma/magma_brainspan_',type,'.gsa.out')
  if(!file.exists(gsa_out_path)) return(NULL)

  res<-fread(cmd=paste0("grep -v '^#' ",gsa_out_path))
  if(all(names(res) != 'FULL_NAME')) res$FULL_NAME<-res$VARIABLE
  res$P.FDR<-p.adjust(res$P, method = 'fdr')

  labels<-fread(paste0(resdir, '/data/brainspan/BrainSpan_labels.tsv'))
  labels<-labels[labels$type == type,]
  res<-merge(res, labels, by.x='FULL_NAME', by.y='variable')
  res<-res[order(res$order), c('label','order','NGENES','BETA','SE','P','P.FDR'), with=F]
  names(res)<-c('Label','Order','N Gene','BETA','SE','P','P.FDR')

  indep_file<-paste0(outdir,"/results/",gwas,'/magma/magma_brainspan_',type,'_conditional.indep.txt')
  keep<-character(0)
  if(file.exists(indep_file) && file.size(indep_file) > 0){
    keep<-labels$label[labels$variable %in% fread(indep_file, header=F)$V1]
  }

  list(res=res, keep=keep)
}

# ---- PoPS / coding annotation / CALDERA blocks ------------------------------

# PoPS gene prioritisation: per-gene ENSGID + PoPS_Score (+ symbol via biomart),
# sorted best-first. NULL when pops is off or no output for this GWAS.
read_pops <- function(config, gwas){
  if(read_param(config = config, param = 'pops', return_obj = F) != "T") return(NULL)
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  resdir <- read_param(config = config, param = 'resdir', return_obj = F)
  f <- paste0(outdir, '/results/', gwas, '/pops/', gwas, '.GW.pops.preds')
  if(!file.exists(f)) return(NULL)
  dat <- fread(f)
  if(!all(c('ENSGID','PoPS_Score') %in% names(dat))) return(NULL)
  dat <- dat[, c('ENSGID','PoPS_Score'), with = FALSE]
  bpath <- paste0(resdir, '/data/biomart/biomart_genes_grch37.tsv')
  if(file.exists(bpath)){
    bm <- tryCatch(unique(fread(bpath, select = c('ensembl_gene_id','external_gene_name'))),
                   error = function(e) NULL)
    if(!is.null(bm)){
      dat <- merge(dat, bm, by.x = 'ENSGID', by.y = 'ensembl_gene_id', all.x = TRUE, sort = FALSE)
      setnames(dat, 'external_gene_name', 'Gene')
    }
  }
  if(!('Gene' %in% names(dat))) dat$Gene <- NA_character_
  dat <- dat[order(-dat$PoPS_Score), c('ENSGID','Gene','PoPS_Score'), with = FALSE]
  as.data.frame(dat)
}

# Credible-set coding annotation: per-cs summary + per-variant long table.
# NULL when credset_coding_annot is off or no output for this GWAS.
read_credset_coding <- function(config, gwas){
  if(read_param(config = config, param = 'credset_coding_annot', return_obj = F) != "T") return(NULL)
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  s <- paste0(outdir, '/results/', gwas, '/finemap/', gwas, '.GW.credset_coding_summary.csv')
  l <- paste0(outdir, '/results/', gwas, '/finemap/', gwas, '.GW.credset_coding.csv')
  if(!file.exists(s)) return(NULL)
  list(summary  = fread(s),
       variants = if(file.exists(l)) fread(l) else NULL)
}

# CALDERA per-credible-set gene probabilities. NULL when caldera is off/absent.
read_caldera <- function(config, gwas){
  if(read_param(config = config, param = 'caldera', return_obj = F) != "T") return(NULL)
  outdir <- read_param(config = config, param = 'outdir', return_obj = F)
  f <- paste0(outdir, '/results/', gwas, '/caldera/', gwas, '.GW.caldera.csv')
  if(!file.exists(f)) return(NULL)
  fread(f)
}
