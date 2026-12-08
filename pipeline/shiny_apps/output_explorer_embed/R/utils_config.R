#' Parse config flags from a config character vector
#'
#' @param config Character vector from readLines of config file
#' @return Named list of logicals for each config flag and composite flags
parse_config_flags <- function(config) {

  flag <- function(config, param) {
    match <- config[grepl(paste0('^', param, ':'), config)]
    if (length(match) == 0) return(FALSE)
    match[1] == paste0(param, ": T")
  }

  clump <- flag(config, "clump")
  # COJO: either engine (GCTA 'cojo' or Manc 'manc_cojo') populates the same packaged
  # snp_assoc$cojo object, so treat either as "COJO ran" for showing the COJO surface.
  cojo <- flag(config, "cojo") || flag(config, "manc_cojo")
  finemap <- flag(config, "finemap")
  sbayesrc <- flag(config, "sbayesrc")
  sbayesrc_r <- flag(config, "sbayesrc_r")
  sumher <- flag(config, "sumher")
  ldsc <- flag(config, "ldsc")

  # Bivariate LDSC: enabled if gencor_gwas_list is set (not NA / empty)
  gencor_line <- config[grepl('^gencor_gwas_list:', config)]
  ldsc_gencor <- length(gencor_line) > 0 &&
                 !gencor_line[1] %in% c('gencor_gwas_list: NA', 'gencor_gwas_list: ')

  # Within-primary-list bivariate LDSC: T/F flag.
  gencor_within <- flag(config, "gencor_within_gwas_list")

  magma_gene <- flag(config, "magma_gene")

  # Effector-gene prioritisation + credible-set coding annotation.
  pops <- flag(config, "pops")
  caldera <- flag(config, "caldera")
  credset_coding_annot <- flag(config, "credset_coding_annot")

  twas_panel_psychencode <- flag(config, "twas_panel_psychencode")
  twas_panel_fusion <- flag(config, "twas_panel_fusion")
  twas_panel_fetal_brain <- flag(config, "twas_panel_fetal_brain")
  twas_panel_herv <- flag(config, "twas_panel_herv")
  # Framework-ingested (registry) panels have their own config_flag; the viewer has
  # no registry, so detect them by prefix: any `twas_panel_*` / `smr_panel_*: T`.
  any_flag <- function(config, prefix) any(grepl(paste0('^', prefix, '[^:]+: T$'), config))
  twas <- any(twas_panel_psychencode, twas_panel_fusion, twas_panel_fetal_brain, twas_panel_herv,
              any_flag(config, "twas_panel_"))
  smr_registry <- any_flag(config, "smr_panel_")
  twas_conditional <- flag(config, "twas_conditional") & twas == TRUE

  smr_expression_panel_psychencode <- flag(config, "smr_expression_panel_psychencode")
  smr_expression_panel_metabrain_basalganglia <- flag(config, "smr_expression_panel_metabrain_basalganglia")
  smr_expression_panel_metabrain_cerebellum <- flag(config, "smr_expression_panel_metabrain_cerebellum")
  smr_expression_panel_metabrain_cortex <- flag(config, "smr_expression_panel_metabrain_cortex")
  smr_expression_panel_metabrain_hippocampus <- flag(config, "smr_expression_panel_metabrain_hippocampus")
  smr_expression_panel_metabrain_spinalcord <- flag(config, "smr_expression_panel_metabrain_spinalcord")
  smr_expression_panel_eqtlgen <- flag(config, "smr_expression_panel_eqtlgen")

  pwas_panel_rosmap <- flag(config, "pwas_panel_rosmap")
  pwas_panel_banner <- flag(config, "pwas_panel_banner")

  smr_protein_panel_rosmap <- flag(config, "smr_protein_panel_rosmap")

  gcsc <- flag(config, "gcsc")
  magma_drugtargetor <- flag(config, "magma_drugtargetor")
  twas_gsea_lincs <- flag(config, "twas_gsea_lincs")
  twas_so_lincs <- flag(config, "twas_so_lincs")
  dgi_db_comp <- flag(config, "dgi_db_comp")
  twas_gsea_drugtargetor <- flag(config, "twas_gsea_drugtargetor")
  twas_gsea_drugtargetor_nondirectional <- flag(config, "twas_gsea_drugtargetor_nondirectional")
  twas_gsea_cmap <- flag(config, "twas_gsea_cmap")

  # Pathway (MSigDB .gmt) enrichment via MAGMA + non-directional TWAS-GSEA.
  magma_pathway    <- flag(config, "magma_pathway")
  twas_gsea_pathway <- flag(config, "twas_gsea_pathway")
  pathway <- any(magma_pathway, twas_gsea_pathway)

  tissue_magma <- flag(config, "tissue_magma")
  brainspan_magma <- flag(config, "brainspan_magma")

  # Composite flags
  mol_assoc <- any(magma_gene,
                   twas,
                   smr_expression_panel_psychencode,
                   smr_expression_panel_metabrain_basalganglia,
                   smr_expression_panel_metabrain_cerebellum,
                   smr_expression_panel_metabrain_cortex,
                   smr_expression_panel_metabrain_hippocampus,
                   smr_expression_panel_metabrain_spinalcord,
                   smr_expression_panel_eqtlgen,
                   smr_registry,
                   pwas_panel_rosmap,
                   pwas_panel_banner,
                   smr_protein_panel_rosmap)

  metabrain <- any(smr_expression_panel_metabrain_basalganglia,
                   smr_expression_panel_metabrain_cerebellum,
                   smr_expression_panel_metabrain_cortex,
                   smr_expression_panel_metabrain_hippocampus,
                   smr_expression_panel_metabrain_spinalcord)

  smr_expression <- any(smr_expression_panel_psychencode,
                        metabrain,
                        smr_expression_panel_eqtlgen,
                        smr_registry)

  expression <- any(twas,
                    smr_expression)

  psychencode <- any(twas_panel_psychencode,
                     smr_expression_panel_psychencode)

  protein <- any(pwas_panel_rosmap,
                 pwas_panel_banner,
                 smr_protein_panel_rosmap)

  drug <- any(dgi_db_comp,
              magma_drugtargetor,
              twas_gsea_lincs,
              twas_so_lincs,
              twas_gsea_drugtargetor,
              twas_gsea_drugtargetor_nondirectional,
              twas_gsea_cmap)

  list(
    clump = clump,
    cojo = cojo,
    finemap = finemap,
    sbayesrc = sbayesrc,
    sbayesrc_r = sbayesrc_r,
    sumher = sumher,
    ldsc = ldsc,
    ldsc_gencor = ldsc_gencor,
    gencor_within = gencor_within,
    magma_gene = magma_gene,
    twas_panel_psychencode = twas_panel_psychencode,
    twas_panel_fusion = twas_panel_fusion,
    twas_panel_fetal_brain = twas_panel_fetal_brain,
    twas_panel_herv = twas_panel_herv,
    twas = twas,
    twas_conditional = twas_conditional,
    smr_expression_panel_psychencode = smr_expression_panel_psychencode,
    smr_expression_panel_metabrain_basalganglia = smr_expression_panel_metabrain_basalganglia,
    smr_expression_panel_metabrain_cerebellum = smr_expression_panel_metabrain_cerebellum,
    smr_expression_panel_metabrain_cortex = smr_expression_panel_metabrain_cortex,
    smr_expression_panel_metabrain_hippocampus = smr_expression_panel_metabrain_hippocampus,
    smr_expression_panel_metabrain_spinalcord = smr_expression_panel_metabrain_spinalcord,
    smr_expression_panel_eqtlgen = smr_expression_panel_eqtlgen,
    pwas_panel_rosmap = pwas_panel_rosmap,
    pwas_panel_banner = pwas_panel_banner,
    smr_protein_panel_rosmap = smr_protein_panel_rosmap,
    gcsc = gcsc,
    magma_drugtargetor = magma_drugtargetor,
    twas_gsea_lincs = twas_gsea_lincs,
    twas_so_lincs = twas_so_lincs,
    dgi_db_comp = dgi_db_comp,
    twas_gsea_drugtargetor = twas_gsea_drugtargetor,
    twas_gsea_drugtargetor_nondirectional = twas_gsea_drugtargetor_nondirectional,
    twas_gsea_cmap = twas_gsea_cmap,
    magma_pathway = magma_pathway,
    twas_gsea_pathway = twas_gsea_pathway,
    pathway = pathway,
    tissue_magma = tissue_magma,
    brainspan_magma = brainspan_magma,
    mol_assoc = mol_assoc,
    metabrain = metabrain,
    smr_expression = smr_expression,
    expression = expression,
    psychencode = psychencode,
    protein = protein,
    drug = drug,
    pops = pops,
    caldera = caldera,
    credset_coding_annot = credset_coding_annot,
    effector = any(pops, caldera, credset_coding_annot)
  )
}
