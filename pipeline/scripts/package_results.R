#!/usr/bin/Rscript
library("optparse")

option_list <- list(
  make_option("--config", action = "store", default = NA, type = "character",
              help = "Path to config file [required]")
)

option_list <- c(option_list, list(
  make_option("--pipeline_dir", action="store", default=NA, type="character",
              help="Path to the pipeline directory [required]")
))

opt = parse_args(OptionParser(option_list=option_list))
options(pipeline_dir = opt$pipeline_dir)

library(data.table)
library(jsonlite)
source(file.path(opt$pipeline_dir, 'scripts', 'functions', 'utils_functions.R'))
source_all(file.path(opt$pipeline_dir, 'scripts', 'functions'))
# Write-up generator lives in a subdirectory (source_all is non-recursive).
source_all(file.path(opt$pipeline_dir, 'scripts', 'functions', 'writeup'))
source(file.path(opt$pipeline_dir, 'scripts', 'reader.R'))

# Read in config: merge default config with user config (user takes priority)
library(yaml)
default_config <- read_yaml(file.path(opt$pipeline_dir, 'config.yaml'))
user_config <- read_yaml(opt$config)
merged_config <- default_config
merged_config[names(user_config)] <- user_config

# Convert to readLines-style character vector for downstream compatibility
config <- vapply(names(merged_config), function(k) {
  v <- merged_config[[k]]
  if (is.null(v) || (length(v) == 1 && is.na(v))) {
    paste0(k, ": NA")
  } else if (length(v) > 1) {
    paste0(k, ": [", paste0("'", v, "'", collapse = ","), "]")
  } else {
    paste0(k, ": ", v)
  }
}, character(1), USE.NAMES = FALSE)

# Read in config parameters
gwas_list<-read_param(config = opt$config, param = 'gwas_list', return_obj = T)
outdir <- read_param(config = opt$config, param = 'outdir', return_obj = F)

# Harvest a per-symbol genomic position map from the in-memory molecular
# method tables (MAGMA gene bounds, FUSION P0/P1, SMR BP), mirroring the Shiny
# app's build_gene_position_map() so the viewer can skip that harvest at render
# time (the "by locus" ordering was re-aggregating these blocks on every
# re-plot). Returns data.frame(ID, CHR, BP), one row per symbol (CHR = first,
# BP = median), or an empty frame when no position-bearing method ran. The app
# still prefers its canonical reference and only uses this as the harvest source,
# so locus assignment is unchanged — just precomputed.
harvest_gene_positions <- function(mol_assoc) {
  pos <- NULL
  add_pos <- function(id, chr, bp) {
    ok <- !is.na(id) & !is.na(chr) & !is.na(bp)
    if (!any(ok)) return(invisible(NULL))
    pos <<- rbind(pos, data.frame(ID = as.character(id)[ok],
                                  CHR = suppressWarnings(as.numeric(chr))[ok],
                                  BP  = suppressWarnings(as.numeric(bp))[ok],
                                  stringsAsFactors = FALSE))
  }
  get_res <- function(o) {
    if (is.null(o)) return(NULL)
    r <- o[["res"]]; if (is.null(r)) r <- o[["results"]]
    r
  }
  m <- mol_assoc$magma
  if (!is.null(m) && all(c("ID", "CHR", "START", "STOP") %in% names(m)))
    add_pos(m$ID, m$CHR, (as.numeric(m$START) + as.numeric(m$STOP)) / 2)
  for (o in list(mol_assoc$exp$fusion, mol_assoc$protein$fusion)) {
    r <- get_res(o)
    if (!is.null(r) && all(c("Gene Symbol", "CHR", "P0", "P1") %in% names(r)))
      add_pos(r$`Gene Symbol`, r$CHR, (as.numeric(r$P0) + as.numeric(r$P1)) / 2)
  }
  for (o in list(mol_assoc$exp$smr, mol_assoc$protein$smr)) {
    r <- get_res(o)
    if (!is.null(r) && all(c("Gene Symbol", "CHR", "BP") %in% names(r)))
      add_pos(r$`Gene Symbol`, r$CHR, r$BP)
  }
  if (is.null(pos) || nrow(pos) == 0)
    return(data.frame(ID = character(0), CHR = numeric(0), BP = numeric(0)))
  pos <- pos[!is.na(pos$CHR) & !is.na(pos$BP), ]
  agg <- aggregate(BP ~ ID, data = pos, FUN = median)
  chr <- aggregate(CHR ~ ID, data = pos, FUN = function(x) x[1])
  merge(chr, agg, by = "ID")
}

# --- Panel ancestry (single source of truth: panels/registry.yaml) -----------
# Map a packaged result PANEL label -> training ancestry. The registry is keyed
# by id; the packaged tables carry the display label (and the two GTEx panels with
# no tidy label carry the raw id), so key the map on BOTH id and display_name.
# panel_registry.R / ancestry_match.R are auto-sourced by source_all() above.
panel_registry <- tryCatch(
  load_panel_registry(file.path(opt$pipeline_dir, 'panels', 'registry.yaml')),
  error = function(e) { message("WARNING: panel registry unreadable: ",
                                conditionMessage(e)); NULL })
.panel_ancestry_map <- character(0)
if (!is.null(panel_registry)) {
  ids  <- vapply(panel_registry, function(e) as.character(e$id),            character(1))
  dns  <- vapply(panel_registry, function(e) as.character(e$display_name),  character(1))
  ancs <- vapply(panel_registry, function(e) as.character(e$ancestry),      character(1))
  .panel_ancestry_map <- c(stats::setNames(ancs, ids), stats::setNames(ancs, dns))
  .panel_ancestry_map <- .panel_ancestry_map[!duplicated(names(.panel_ancestry_map))]
}

# Add panel_ancestry + ancestry_match columns to a molecular-method result table
# and suppress the named cross-ancestry-invalid columns (FUSION COLOC / SMR HEIDI)
# ONLY on rows whose panel is ancestry-mismatched to this GWAS. A panel absent from
# the registry (e.g. an external user panel) is assumed EUR - this reproduces the
# previous blanket "non-EUR GWAS => suppress everything" behaviour exactly for all
# existing (EUR-panel) runs, while making matched non-EUR panels first-class.
.tag_panel_ancestry <- function(df, gwas_pop, suppress_cols) {
  if (is.null(df) || !("PANEL" %in% names(df))) return(df)
  pa <- unname(.panel_ancestry_map[as.character(df$PANEL)])
  pa[is.na(pa)] <- "EUR"                       # unknown panel => assumed EUR
  am <- ancestry_match_vec(gwas_pop, pa)
  df$panel_ancestry <- pa
  df$ancestry_match <- am
  mism <- !is.na(am) & am == "mismatch"
  if (any(mism)) for (cc in intersect(suppress_cols, names(df))) {
    v <- df[[cc]]; v[mism] <- NA; df[[cc]] <- v
  }
  df
}

output<-list()
for(gwas_i in gwas_list$name){

  ##################
  # GWAS QC
  ##################

  # Cross-ancestry flag: a non-EUR GWAS runs TWAS/PWAS/SMR against EUR-trained
  # weights, so COLOC (FUSION) and HEIDI (SMR) are not valid and are suppressed
  # (NA-ed) below; the flag lets the viewer label those results as approximate.
  gwas_pop_i <- as.character(gwas_list$population[gwas_list$name == gwas_i][1])
  is_cross_ancestry <- !is.na(gwas_pop_i) && toupper(gwas_pop_i) != 'EUR'

  gwas_qc<-list()
  gwas_qc$cross_ancestry_weights <- is_cross_ancestry

  gwas_qc$cleaner_dat<-process_cleaner_log(config=opt$config, gwas=gwas_i)
  gwas_qc$ldsc_dat<-process_ldsc_log(config=opt$config, gwas=gwas_i)
  gwas_qc$sbayesrc_dat<-process_sbayesrc(config=opt$config, gwas=gwas_i)
  gwas_qc$sbayesrc_r_dat<-process_sbayesrc_r(config=opt$config, gwas=gwas_i)
  gwas_qc$sumher_dat<-process_sumher(config=opt$config, gwas=gwas_i)
  gwas_qc$ldsc_gencor_dat<-process_ldsc_gencor(config=opt$config, gwas=gwas_i)
  gwas_qc$ldsc_gencor_within_dat<-process_ldsc_gencor_within(config=opt$config, gwas=gwas_i)

  # Read MAF plot as base64 (if it exists)
  maf_plot_path <- paste0(outdir, '/results/', gwas_i, '/gwas_sumstat/', gwas_i, '.cleaned.MAF_plot.png')
  if (file.exists(maf_plot_path)) {
    gwas_qc$maf_plot_base64 <- base64enc::base64encode(maf_plot_path)
  } else {
    gwas_qc$maf_plot_base64 <- NULL
  }

  qq_plot_path         <- paste0(outdir, '/results/', gwas_i, '/gwas_sumstat/', gwas_i, '.qq_plot.png')
  manhattan_unlab_path <- paste0(outdir, '/results/', gwas_i, '/gwas_sumstat/', gwas_i, '.manhattan_plot.unlabelled.png')
  manhattan_lab_path   <- paste0(outdir, '/results/', gwas_i, '/gwas_sumstat/', gwas_i, '.manhattan_plot.labelled.png')

  gwas_qc$qq_plot_base64                   <- if (file.exists(qq_plot_path))         base64enc::base64encode(qq_plot_path)         else NULL
  gwas_qc$manhattan_plot_unlabelled_base64 <- if (file.exists(manhattan_unlab_path)) base64enc::base64encode(manhattan_unlab_path) else NULL
  gwas_qc$manhattan_plot_labelled_base64   <- if (file.exists(manhattan_lab_path))   base64enc::base64encode(manhattan_lab_path)   else NULL

  # Raw filtered variant data (variants, offsets, indexes, effective P-threshold)
  # for the Shiny app to rebuild the Manhattan plot on the fly with user-facing
  # knobs (theme, thresholds, gene labels, ...).
  manhattan_data_path <- paste0(outdir, '/results/', gwas_i, '/gwas_sumstat/', gwas_i, '.manhattan_data.rds')
  gwas_qc$manhattan_data <- if (file.exists(manhattan_data_path)) readRDS(manhattan_data_path) else NULL

  # Genome-wide significant signals removed during QC: a summary (counts by reason, loci,
  # and which loci lost their entire GW-significant signal) plus the raw-input (pre-reference)
  # thinned Manhattan data with a removed flag/reason, so the app can show what was dropped.
  # file.exists-guarded so bundles produced before this feature still load unchanged.
  lost_signals_path <- paste0(outdir, '/results/', gwas_i, '/gwas_sumstat/', gwas_i, '.lost_signals.rds')
  gwas_qc$lost_signals <- if (file.exists(lost_signals_path)) readRDS(lost_signals_path) else NULL

  manhattan_raw_path <- paste0(outdir, '/results/', gwas_i, '/gwas_sumstat/', gwas_i, '.cleaned.manhattan_raw.rds')
  gwas_qc$manhattan_raw <- if (file.exists(manhattan_raw_path)) readRDS(manhattan_raw_path) else NULL

  ##################
  # SNP associations
  ##################

  snp_assoc<-list()

  if(read_param(config = opt$config, param = 'clump', return_obj = F) == "T"){
    snp_assoc$clump<-fread(paste0(outdir,'/results/',gwas_i,'/clump/',gwas_i,'.GW.clump.clean.csv'))

    # Marks a bundle packaged by a pipeline that supports the interactive locus
    # dashboard in the viewer (clumping is the only hard requirement; fine-mapping
    # / CALDERA / coloc panels degrade gracefully when not run). Absent on older
    # bundles, which fall back to the static locus-plot PNGs below.
    snp_assoc$locus_plot_v2 <- TRUE

    locus_plots_dir <- paste0(outdir, '/results/', gwas_i, '/locus_plots/')
    if (dir.exists(locus_plots_dir)) {
      locus_pngs <- list.files(locus_plots_dir, pattern = '\\.png$', full.names = TRUE)
      if (length(locus_pngs) > 0) {
        snp_ids <- sub(paste0('^', gwas_i, '\\.locus_plot\\.'), '', basename(locus_pngs))
        snp_ids <- sub('\\.png$', '', snp_ids)
        snp_assoc$locus_plots <- setNames(
          lapply(locus_pngs, base64enc::base64encode),
          snp_ids
        )
      }
    }

    # Full windowed per-SNP association (SNP/CHR/BP/P + r^2-to-lead) and the
    # recombination track per clump lead (written by plot_locus_zoom.R), so the
    # viewer's interactive locus plot is dense, LD-coloured and recomb-tracked
    # even without fine-mapping (e.g. at suggestive loci).
    clump_ld2l <- paste0(outdir, '/results/', gwas_i, '/clump/', gwas_i, '.GW.clump.ld_to_lead.csv')
    if (file.exists(clump_ld2l)) {
      snp_assoc$ld_to_lead <- fread(clump_ld2l)
      # Slim the dense per-SNP scatter: the rsID column dominates this table's size
      # and the viewer joins r^2 onto the association points by CHR:BP (BP is kept),
      # not by rsID. Round r^2 (plotted only as 5 LD bins) to help compression.
      if ('SNP' %in% names(snp_assoc$ld_to_lead)) snp_assoc$ld_to_lead[, SNP := NULL]
      if ('r2'  %in% names(snp_assoc$ld_to_lead)) snp_assoc$ld_to_lead[, r2 := round(r2, 3)]
    }
    clump_recomb <- paste0(outdir, '/results/', gwas_i, '/clump/', gwas_i, '.GW.clump.recomb.csv')
    if (file.exists(clump_recomb)) snp_assoc$clump_recomb <- fread(clump_recomb)
  } else {
    snp_assoc$clump<-NULL
  }

  # COJO: the website now selects Manc-COJO, which writes the same clean.csv/status.csv
  # schema (via process_cojo.R --method manc) as GCTA-COJO. Prefer Manc when enabled,
  # else GCTA, so the packaged snp_assoc$cojo is engine-agnostic. GCTA (cojo: T) remains
  # available for internal comparison. (The subdir and the ".GW.<x>." infix share a name.)
  cojo_gcta <- isTRUE(read_param(config = opt$config, param = 'cojo', return_obj = F) == "T")
  cojo_manc <- isTRUE(read_param(config = opt$config, param = 'manc_cojo', return_obj = F) == "T")
  if(cojo_gcta || cojo_manc){
    cojo_sub <- if(cojo_manc) 'manc_cojo' else 'cojo'
    cojo_csv<-paste0(outdir,'/results/',gwas_i,'/',cojo_sub,'/',gwas_i,'.GW.',cojo_sub,'.clean.csv')
    if(file.exists(cojo_csv)){
      snp_assoc$cojo<-fread(cojo_csv)
      snp_assoc$cojo<-snp_assoc$cojo[order(snp_assoc$cojo$CHR, snp_assoc$cojo$BP),]
    } else {
      snp_assoc$cojo<-NULL
    }

    # Carry the per-chromosome COJO status. GCTA-COJO drops a chromosome whose independent
    # signals exceed the LD reference size (status 'reference_too_small'); Manc-COJO keeps
    # such chromosomes (status 'exceeds_reference_n'), so only 'reference_too_small' counts
    # as a dropped chromosome for the viewer banner.
    cojo_status_csv<-paste0(outdir,'/results/',gwas_i,'/',cojo_sub,'/',gwas_i,'.GW.',cojo_sub,'.status.csv')
    if(file.exists(cojo_status_csv)){
      cojo_status_tab<-fread(cojo_status_csv)
      failed_chrs<-cojo_status_tab$chr[cojo_status_tab$status == 'reference_too_small']
      snp_assoc$cojo_status<-list(
        failed_chrs = failed_chrs,
        n_failed    = length(failed_chrs),
        any_failed  = length(failed_chrs) > 0,
        all_failed  = length(failed_chrs) > 0 && (is.null(snp_assoc$cojo) || nrow(snp_assoc$cojo) == 0)
      )
    } else {
      snp_assoc$cojo_status<-NULL
    }
  } else {
    snp_assoc$cojo<-NULL
    snp_assoc$cojo_status<-NULL
  }

  if(read_param(config = opt$config, param = 'finemap', return_obj = F) == "T"){
    snp_assoc$susie<-list()
    snp_assoc$susie$L10<-process_susie(outdir=outdir, gwas=gwas_i, L=10)
    snp_assoc$susie$L1<-process_susie(outdir=outdir, gwas=gwas_i, L=1)
    # Locus-plot inputs (NULL on older jobs): full-locus per-SNP PIP + r^2-to-lead.
    snp_assoc$susie$locus_pip_L10<-process_susie_locus_pip(outdir=outdir, gwas=gwas_i, L=10)
    snp_assoc$susie$locus_pip_L1<-process_susie_locus_pip(outdir=outdir, gwas=gwas_i, L=1)
    snp_assoc$susie$ld_to_lead<-process_susie_ld_to_lead(outdir=outdir, gwas=gwas_i)
    snp_assoc$susie$recomb<-process_susie_recomb(outdir=outdir, gwas=gwas_i)
  } else {
    snp_assoc$susie<-NULL
  }

  #################
  # Molecular associations
  #################

  mol_assoc<-list()

  ######
  # Expression
  ######

  mol_assoc$exp<-list()

  ###
  # FUSION
  ###

  mol_assoc$exp$fusion<-read_fusion_exp(config=opt$config, gwas=gwas_i)

  ###
  # SMR
  ###

  mol_assoc$exp$smr<-read_smr_exp(config=opt$config, gwas=gwas_i)

  ######
  # Protein
  ######

  mol_assoc$protein<-list()

  ###
  # FUSION
  ###

  mol_assoc$protein$fusion<-read_fusion_protein(config=opt$config, gwas=gwas_i)

  ###
  # SMR
  ###

  mol_assoc$protein$smr<-read_smr_protein(config=opt$config, gwas=gwas_i)

  ######
  # MAGMA
  ######

  mol_assoc$magma<-read_magma_gene(config=opt$config, gwas=gwas_i)

  ######
  # PoPS gene prioritisation
  ######

  mol_assoc$pops<-read_pops(config=opt$config, gwas=gwas_i)

  # Tag every molecular-method result row with its panel's training ancestry
  # (panel_ancestry) and whether that matches this GWAS's population
  # (ancestry_match), and suppress the cross-ancestry-invalid statistics (FUSION
  # COLOC / SMR HEIDI) only on MISMATCHED rows. See .tag_panel_ancestry above.
  # For an all-EUR-panel run this reproduces the former blanket behaviour (EUR
  # GWAS: nothing suppressed; non-EUR GWAS: everything suppressed); a panel whose
  # ancestry matches the GWAS now keeps valid COLOC/HEIDI and can be high confidence.
  # gwas_qc$cross_ancestry_weights (above) is kept unchanged for the current viewer.
  mol_assoc$exp$fusion$res         <- .tag_panel_ancestry(mol_assoc$exp$fusion$res,         gwas_pop_i, c('COLOC.PP3','COLOC.PP4','COLOC_logical'))
  mol_assoc$protein$fusion$results <- .tag_panel_ancestry(mol_assoc$protein$fusion$results, gwas_pop_i, c('COLOC.PP3','COLOC.PP4','COLOC_logical'))
  mol_assoc$exp$smr$results        <- .tag_panel_ancestry(mol_assoc$exp$smr$results,        gwas_pop_i, 'p_HEIDI')
  mol_assoc$protein$smr$results    <- .tag_panel_ancestry(mol_assoc$protein$smr$results,    gwas_pop_i, 'p_HEIDI')

  ######
  # Nearest
  ######

  mol_assoc$nearest<-list()

  if(read_param(config = opt$config, param = 'clump', return_obj = F) == "T"){
    mol_assoc$nearest$clump<-identify_nearest(snp_assoc$clump$NearestGene)
    # Protein-coding-only nearest genes (for the heatmap Nearest-gene facet's
    # protein-coding toggle); absent in clump CSVs predating the column.
    if("NearestGeneProteinCoding" %in% names(snp_assoc$clump))
      mol_assoc$nearest$clump_pc<-identify_nearest(snp_assoc$clump$NearestGeneProteinCoding)
  }

  if(read_param(config = opt$config, param = 'cojo', return_obj = F) == "T" && !is.null(snp_assoc$cojo) && nrow(snp_assoc$cojo) > 0){
    mol_assoc$nearest$cojo<-identify_nearest(snp_assoc$cojo$NearestGene)
  }

  ######
  # Finemapping
  ######

  mol_assoc$finemap<-list()

  if(read_param(config = opt$config, param = 'finemap', return_obj = F) == "T"){
    # as.character guards the no-signal case: an empty finemap CSV makes
    # process_susie return a 0-row table whose $Gene is logical(0), which
    # strsplit rejects as a non-character argument.
    mol_assoc$finemap$L1<-unlist(strsplit(as.character(snp_assoc$susie$L1$Gene), ', '))
    mol_assoc$finemap$L1<-mol_assoc$finemap$L1[mol_assoc$finemap$L1 != 'None']
    mol_assoc$finemap$L10<-unlist(strsplit(as.character(snp_assoc$susie$L10$Gene), ', '))
    mol_assoc$finemap$L10<-mol_assoc$finemap$L10[mol_assoc$finemap$L10 != 'None']
  } else {
    mol_assoc$finemap<-NULL
  }

  ######
  # Gene positions (precomputed locus map for the viewer's "by locus" layout)
  ######

  mol_assoc$gene_positions<-harvest_gene_positions(mol_assoc)

  #################
  # Drug repruposing
  #################

  tx<-list()

  ######
  # Drug-specific
  ######

  tx$drug<-list()

  ###
  # MAGMA
  ###

  tx$drug$magma<-read_magma_drug(config=opt$config, gwas=gwas_i)

  ###
  # GCSC
  ###

  tx$drug$gcsc <- read_gcsc(config = opt$config, gwas = gwas_i)

  ###
  # TWAS-GSEA
  ###

  tx$drug$twas_gsea<-read_twas_gsea_drug(config=opt$config, gwas=gwas_i, mode='directional')
  tx$drug$twas_gsea_nondir<-read_twas_gsea_drug(config=opt$config, gwas=gwas_i, mode='nondirectional')

  ######
  # ATC
  ######

  tx$atc<-list()

  ###
  # MAGMA
  ###

  tx$atc$magma<-read_magma_drug_atc(config=opt$config, gwas=gwas_i)

  ###
  # GCSC
  ###

  tx$atc$gcsc<-read_gcsc_atc(config=opt$config, gwas=gwas_i)

  ###
  # TWAS-GSEA
  ###

  tx$atc$twas_gsea<-read_twas_gsea_atc(config=opt$config, gwas=gwas_i, mode='directional')
  tx$atc$twas_gsea_nondir<-read_twas_gsea_atc(config=opt$config, gwas=gwas_i, mode='nondirectional')

  # Drug-level GLS ATC enrichment (DRUGSETS-style; recommended) + per-gene evidence
  # (drill-down). NULL when the analysis wasn't run -> block absent -> app falls back to tx/atc.
  tx$atc_gls<-read_twas_gsea_atc_gls(config=opt$config, gwas=gwas_i)     # TWAS-GSEA GLS (directional, per panel)
  tx$atc_gls_magma<-read_magma_atc_gls(config=opt$config, gwas=gwas_i)   # MAGMA GLS (non-directional, genome-wide)
  # Drug-level VIF-OLS ATC enrichment (CAMERA-style; recommended). Rides the same flags as the GLS.
  tx$atc_vif<-read_twas_gsea_atc_vif(config=opt$config, gwas=gwas_i)     # TWAS-GSEA VIF-OLS (directional, per panel)
  tx$atc_vif_magma<-read_magma_atc_vif(config=opt$config, gwas=gwas_i)   # MAGMA VIF-OLS (non-directional, genome-wide)
  tx$evidence<-read_drug_targetor_evidence(config=opt$config, gwas=gwas_i)               # TWAS-GSEA per-gene evidence
  tx$evidence_magma<-read_magma_drug_targetor_evidence(config=opt$config, gwas=gwas_i)   # MAGMA per-gene evidence (drug drill-down)

  ######
  # CMAP TWAS-GSEA (per-signature drug + per-MOA enrichment)
  ######

  tx$cmap<-list()
  tx$cmap$drug<-read_twas_gsea_cmap_drug(config=opt$config, gwas=gwas_i)
  tx$cmap$moa<-read_twas_gsea_cmap_moa(config=opt$config, gwas=gwas_i)

  # Pathway enrichment (MSigDB-style .gmt files) — see read_pathway_*
  # helpers for the pooled-FDR contract.
  tx$pathway<-list()
  tx$pathway$magma<-read_pathway_magma(config=opt$config, gwas=gwas_i)
  tx$pathway$twas_gsea<-read_pathway_twas_gsea(config=opt$config, gwas=gwas_i)

  #################
  # Tissue Enrichment
  #################

  tissue<-list()

  ######
  # Tissue-specific
  ######

  tissue$specific<-read_magma_tissue(config=opt$config, gwas=gwas_i, type='specific')

  ######
  # BrainSpan developmental stages / ages
  ######

  brainspan<-list(stage=read_magma_brainspan(config=opt$config, gwas=gwas_i, type='stage'),
                  age=read_magma_brainspan(config=opt$config, gwas=gwas_i, type='age'))
  if(!all(sapply(brainspan, is.null))) tissue$brainspan<-brainspan

  #################
  # Credible-set coding annotation + CALDERA effector-gene probabilities
  #################

  credset_coding<-read_credset_coding(config=opt$config, gwas=gwas_i)
  caldera<-read_caldera(config=opt$config, gwas=gwas_i)

  ################
  # Package results
  ################

  # Split the two heavy per-SNP locus-plot structures out of snp_assoc into their
  # own sibling blocks, so the viewer loads only the small core (clump/cojo/...)
  # when the SNP-Associations tab opens, and pulls ld_to_lead / susie lazily only
  # when a locus plot is actually drawn. NULL siblings are skipped by the save loop.
  snp_assoc_ld_to_lead <- snp_assoc$ld_to_lead; snp_assoc$ld_to_lead <- NULL
  snp_assoc_susie      <- snp_assoc$susie;      snp_assoc$susie      <- NULL

  output[[gwas_i]]<-list( gwas_qc=gwas_qc,
                          snp_assoc=snp_assoc,
                          snp_assoc_ld_to_lead=snp_assoc_ld_to_lead,
                          snp_assoc_susie=snp_assoc_susie,
                          mol_assoc=mol_assoc,
                          tx=tx,
                          tissue=tissue,
                          credset_coding=credset_coding,
                          caldera=caldera)

}

################
# Write split bundle
################

# `.gd_block_ids`, `.gd_traverse`, `.gd_row_count` come from reader.R.
# The block IDs there are the canonical set; we walk them per-GWAS and
# write only the blocks whose value is non-NULL.

pkg_dir     <- file.path(outdir, 'results', 'package')
bundle_path <- file.path(outdir, 'results', 'bundle.tar.gz')

# Snakemake declares pkg_dir/manifest.json as the output — the directory
# already exists via `directory()`-style implicit creation, but rerun after
# manual deletion should still succeed. If a previous package exists, clear
# it to avoid stale block files (e.g. a block that was previously present
# but is now empty because config was toggled).
if (dir.exists(pkg_dir)) unlink(pkg_dir, recursive = TRUE)
dir.create(pkg_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(pkg_dir, 'configuration'), showWarnings = FALSE)
dir.create(file.path(pkg_dir, 'gwas'),          showWarnings = FALSE)

# Read pipeline version from VERSION at repo root. Previously derived from
# `git describe --tags` at runtime, which failed under non-owner UIDs
# (CVE-2022-24765) and needed a scoped safe.directory workaround.
version_path <- file.path(dirname(opt$pipeline_dir), 'VERSION')
pipeline_version <- if (file.exists(version_path)) trimws(readLines(version_path, n = 1L)) else NA_character_

# --- Provenance beyond the VERSION string ------------------------------------
# The VERSION string alone can't distinguish two different dev commits that both
# read e.g. "1.1.0". Record enough to make each bundle self-describing and to
# DETECT reference-data drift on a rerun (see the pipeline-versioning work).
#
# Exact commit + tag come from the release worktree's RELEASE.json (written by
# bin/cut_release.sh). For a fallback run off repo/current there is no
# RELEASE.json, so these stay NA - we deliberately do NOT shell out to git (same
# non-owner-UID reason the VERSION read replaced `git describe`).
release_path <- file.path(dirname(opt$pipeline_dir), 'RELEASE.json')
release <- if (file.exists(release_path)) jsonlite::read_json(release_path) else list()
pipeline_commit <- if (!is.null(release$commit))  as.character(release$commit)  else NA_character_
pipeline_tag    <- if (!is.null(release$version)) as.character(release$version) else NA_character_

# Conda env specs the pinned code declares (md5 of each envs/*.yaml). Combined
# with the pinned commit these determine the built environments, since Snakemake
# content-addresses conda envs by their YAML.
env_files <- sort(Sys.glob(file.path(opt$pipeline_dir, 'envs', '*.yaml')))
conda_envs <- if (length(env_files))
  as.list(setNames(unname(tools::md5sum(env_files)), basename(env_files))) else NULL

# Reference-data stamp: pipeline_resources is shared + mutable, so record enough
# to flag drift on a rerun - especially the secondary-GWAS catalog, which grew
# from 3 to 63 traits mid-project and directly changes gencor results.
resource_stamp <- NULL
# Read the raw path from merged_config: `config` is an UNNAMED, "readLines-style"
# character vector of "key: value" lines (vapply USE.NAMES=FALSE above), so
# config[['resdir']] never resolves. merged_config is the parsed yaml list.
resdir <- merged_config[['resdir']]
if (!is.null(resdir) && !is.na(resdir) && nzchar(resdir) && dir.exists(resdir)) {
  lv_path <- file.path(resdir, 'last_version.txt')
  sec_dir <- file.path(resdir, 'data', 'secondary_gwas')
  sec_codes <- if (dir.exists(sec_dir))
    sort(sub('\\.sumstats\\.gz$', '', basename(Sys.glob(file.path(sec_dir, '*.sumstats.gz'))))) else character(0)
  resource_stamp <- list(
    resdir               = resdir,
    last_version         = if (file.exists(lv_path)) trimws(suppressWarnings(readLines(lv_path, n = 1L))) else NA_character_,
    secondary_gwas_count = length(sec_codes),
    secondary_gwas_sha1  = if (length(sec_codes))
      digest::digest(paste(sec_codes, collapse = '\n'), algo = 'sha1', serialize = FALSE) else NA_character_
  )
}

blocks_meta <- setNames(vector('list', length(gwas_list$name)), gwas_list$name)
for (gwas_i in gwas_list$name) {
  gdata <- output[[gwas_i]]
  per <- list()
  for (bid in .gd_block_ids) {
    keys  <- strsplit(bid, '/', fixed = TRUE)[[1L]]
    value <- .gd_traverse(gdata, keys)
    if (is.null(value)) next

    block_file <- file.path(pkg_dir, 'gwas', gwas_i, paste0(bid, '.rds'))
    dir.create(dirname(block_file), recursive = TRUE, showWarnings = FALSE)
    # xz compression: ~2-3x smaller than the default gzip on these per-SNP tables
    # (readRDS auto-detects, so the reader needs no change). The dominant snp_assoc
    # blocks shrink the bundle from ~75MB to ~18MB on a large GWAS.
    saveRDS(value, file = block_file, compress = 'xz')

    per[[bid]] <- list(
      bytes = as.integer(file.info(block_file)$size),
      rows  = .gd_row_count(value)
    )
  }
  blocks_meta[[gwas_i]] <- per
}

# Configuration files (character vector + full gwas_list data.frame). These
# stay as .rds because the character vector is what the Shiny app / report
# already consume, and the gwas_list is a data.frame that doesn't round-trip
# through JSON cleanly.
saveRDS(config,    file = file.path(pkg_dir, 'configuration', 'config.rds'),    compress = 'xz')
saveRDS(gwas_list, file = file.path(pkg_dir, 'configuration', 'gwas_list.rds'), compress = 'xz')

# Copy VERSION and reader.R into the bundle so a downloaded bundle is
# self-contained.
if (file.exists(version_path)) file.copy(version_path, file.path(pkg_dir, 'VERSION'), overwrite = TRUE)
file.copy(file.path(opt$pipeline_dir, 'scripts', 'reader.R'),
          file.path(pkg_dir, 'reader.R'), overwrite = TRUE)

# Manifest — small JSON summary loaded first by the viewer.
gwas_meta <- lapply(seq_len(nrow(gwas_list)), function(i) {
  row <- gwas_list[i, ]
  as.list(row)
})

# schema_version 2 adds pipeline_tag/pipeline_commit/conda_envs/resources. The
# additions are purely additive (older readers ignore unknown keys) and nothing
# validates schema_version today, so this doesn't break existing bundles.
# Panel catalog exported from panels/registry.yaml so Django + Shiny read the same
# metadata (ancestry, display name, N, ...) the pipeline ran with. Additive key -
# older readers ignore it; a bundle built before the registry simply omits it.
panels_manifest <- if (!is.null(panel_registry))
  registry_manifest_entries(panel_registry) else NULL

manifest <- list(
  schema_version   = 2L,
  pipeline_version = pipeline_version,
  pipeline_tag     = pipeline_tag,
  pipeline_commit  = pipeline_commit,
  conda_envs       = conda_envs,
  resources        = resource_stamp,
  created_at       = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z", tz = "UTC"),
  config_file      = opt$config,
  gwas             = gwas_meta,
  block_ids        = .gd_block_ids,
  blocks           = blocks_meta,
  panels           = panels_manifest
)

################
# Draft write-up (methods / results / references)
################
# Generate a draft methods section, descriptive results section and cited
# reference list from the resolved config + provenance + result objects. Wrapped
# so a write-up failure can never fail the packaging of the results themselves.
writeup_meta <- tryCatch({
  wu <- generate_writeup(
    output        = output,
    merged_config = merged_config,
    manifest      = manifest,
    pipeline_dir  = opt$pipeline_dir
  )
  wu_dir <- file.path(pkg_dir, 'writeup')
  dir.create(wu_dir, showWarnings = FALSE)
  for (rel in names(wu$files)) {
    dest <- file.path(wu_dir, rel)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    writeLines(wu$files[[rel]], dest)
  }
  wu$meta
}, error = function(e) {
  message("WARNING: write-up generation failed (results still packaged): ", conditionMessage(e))
  list(error = conditionMessage(e))
})

# Record the generated files + generator/schema versions in the manifest.
manifest$writeup <- writeup_meta

# auto_unbox = TRUE turns length-1 vectors into JSON scalars (so
# "pipeline_version": "1.0.0" not ["1.0.0"]). null=null keeps explicit NULLs.
jsonlite::write_json(
  manifest,
  path        = file.path(pkg_dir, 'manifest.json'),
  auto_unbox  = TRUE,
  pretty      = TRUE,
  null        = 'null',
  na          = 'null'
)

################
# Bundle as tarball
################

# tar from parent so the archive contains a `package/` top-level directory.
if (file.exists(bundle_path)) unlink(bundle_path)
tar_status <- system2(
  'tar',
  args = c('-czf', shQuote(bundle_path), '-C', shQuote(dirname(pkg_dir)), basename(pkg_dir))
)
if (!identical(as.integer(tar_status), 0L)) {
  stop("failed to create bundle tarball (tar exit ", tar_status, ")")
}
