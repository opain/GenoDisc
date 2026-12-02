#!/usr/bin/Rscript
suppressMessages(library("optparse"))

option_list = list(
  make_option("--gwas", action="store", default=NA, type='character',
              help="GWAS ID [required]"),
  make_option("--config_file", action="store", default=NA, type='character',
              help="config file [required]")
)

option_list <- c(option_list, list(
  make_option("--pipeline_dir", action="store", default=NA, type="character",
              help="Path to the pipeline directory [required]")
))

opt = parse_args(OptionParser(option_list=option_list))
options(pipeline_dir = opt$pipeline_dir)

library(data.table)
source(file.path(opt$pipeline_dir, 'scripts', 'functions', 'utils_functions.R'))
source_all(file.path(opt$pipeline_dir, 'scripts', 'functions'))

# Read in config parameters
outdir <- read_param(config = opt$config_file, param = 'outdir', return_obj = F)
resdir <- read_param(config = opt$config_file, param = 'resdir', return_obj = F)

gtex_weights <- read_param(config = opt$config_file, param = 'gtex_weights', return_obj = F)
non_gtex_weights <- read_param(config = opt$config_file, param = 'non_gtex_weights', return_obj = F)

weights<-c(gtex_weights, non_gtex_weights)

twas_panel_psychencode <- read_param(config = opt$config_file, param = 'twas_panel_psychencode', return_obj = F)
if(twas_panel_psychencode == "T"){
  weights<-c(weights, 'psychencode')
}

twas_panel_fetal_brain <- read_param(config = opt$config_file, param = 'twas_panel_fetal_brain', return_obj = F)
if(twas_panel_fetal_brain == "T"){
  weights<-c(weights, 'FETAL.BRAIN.RNASEQ')
}

twas_panel_herv <- read_param(config = opt$config_file, param = 'twas_panel_herv', return_obj = F)
if(twas_panel_herv == "T"){
  weights<-c(weights, 'CMC.BRAIN.HERV')
}

external_weights_flag <- read_param(config = opt$config_file, param = 'external_weights', return_obj = F)
if(external_weights_flag == "T"){
  external_weights_pos_path <- read_param(config = opt$config_file, param = 'external_weights_pos_path', return_obj = F)
  external_weights <- gsub('.pos','',basename(external_weights_pos_path))
  weights<-c(weights, external_weights)
}

# Framework-ingested TWAS panels (registry `ingest` block), selected by their
# declared config_flag. Registry-driven so a new FUSION panel needs no edit here.
# panel_registry.R is auto-sourced by source_all() above. .feat_map (id ->
# feature_type) also drives the HERV id handling below.
panel_reg <- tryCatch(load_panel_registry(file.path(opt$pipeline_dir, 'panels', 'registry.yaml')),
                      error = function(e) NULL)
.feat_map <- if(!is.null(panel_reg)) registry_scalar_map(panel_reg, 'feature_type') else character(0)
if(!is.null(panel_reg)){
  for(e in panel_reg){
    ing <- e$ingest
    if(!is.null(ing) && ('TWAS' %in% unlist(e$analysis))){
      fl <- read_param(config = opt$config_file, param = ing$config_flag, return_obj = F)
      if(!is.na(fl) && fl == "T") weights <- c(weights, e$id)
    }
  }
}
weights <- unique(weights)

# Write out this list of SNP-weights as this might be useful elsewhere.
# Use writeLines so each panel is on its own line; downstream readers
# (e.g., read_twas_gsea_* in package_results_functions.R) parse this file with
# read.table(file)$V1, which only picks up the first space-separated token of
# each row -- so a single-line space-separated file would silently drop all
# but the first panel.
writeLines(as.character(weights), paste0(outdir,'/results/',opt$gwas,'/twas/list_of_weights.txt'))

# Read in gene names from pre-downloaded biomart data
biomart<-read.delim(paste0(resdir, '/data/biomart/biomart_genes_grch37.tsv'), stringsAsFactors=FALSE)
Genes<-biomart[,c('ensembl_gene_id','external_gene_name')]
Genes<-Genes[!duplicated(Genes),]

# Read in TWAS resukts and insert external_gene_name
all<-NULL
for(weight_i in weights){
  twas_files<-list.files(path=paste0(outdir,'/results/',opt$gwas,'/twas/',weight_i,'/'), pattern=paste0(opt$twas,'_twas_',weight_i,'_chr'))
  
  twas<-NULL
  for(i in twas_files){
    twas<-rbind(twas, fread(paste0(outdir,'/results/',opt$gwas,'/twas/',weight_i,'/',i)))
  }
  
  twas<-merge(twas,Genes, by.x='ID', by.y='ensembl_gene_id', all.x=T)
  twas<-twas[!duplicated(twas$ID),]
  names(twas)[names(twas) == 'ID']<-'ensembl_gene_id'
  
  twas<-twas[,c('FILE','PANEL','MODEL','BEST.GWAS.Z','NSNP','NWGT','MODELCV.R2','ensembl_gene_id','external_gene_name','CHR','P0','P1','TWAS.Z','TWAS.P','COLOC.PP3','COLOC.PP4'), with=F]
  
  # Create ID column for compatability with post TWAS analyses. HERV features
  # have no gene symbol (biomaRt merge is NA), so keep their original FUSION id
  # (e.g. ERVLE_1p36.32a) rather than NA - this keeps them displayable and avoids
  # NA-id collisions. Gene panels are unchanged (ID = gene symbol as before).
  # Whether a panel is HERV comes from the registry feature_type (so any HERV
  # panel - e.g. CMC.BRAIN.HERV or CMC.BRAIN.HERV.AFR - is handled, not just one
  # hard-coded id). Panels absent from the registry default to gene handling.
  if(identical(unname(.feat_map[weight_i]), 'HERV')){
    twas$ID<-twas$ensembl_gene_id
  } else {
    twas$ID<-twas$external_gene_name
  }
  
  fwrite(twas, paste0(outdir,'/results/',opt$gwas,'/twas/',opt$gwas,'_twas_',weight_i,'_GW_clean.txt.gz'), quote=F, sep=' ', na='NA')
  
  all<-rbind(all, twas)
  
}

###
# Write out combined results
###

fwrite(all, paste0(outdir,'/results/',opt$gwas,'/twas/',opt$gwas,'_twas_GW_clean.txt.gz'), quote=F, sep=' ', na='NA')

# Write file listing chromosomes with transcriptome-wide significant results.
# FDR is pooled across all FUSION expression panels, including HERV: the HERV
# panel is presented alongside the gene panels, so a single BH correction over
# every expression feature keeps significance comparable across panels. When the
# HERV panel is absent this is identical to the gene-only pool (existing panels'
# values unchanged); when present, every panel shares one correction.
all$TWAS.P.FDR<-p.adjust(all$TWAS.P, method='fdr')
write.table(unique(all$CHR[which(all$TWAS.P.FDR < 0.05)]), paste0(outdir,'/results/',opt$gwas,'/twas/',opt$gwas,'_twas_sig_chr.txt'), row.names=F, col.names=T, quote=F)

# Write out transcriptome-wide significant results
names(all)[names(all) == 'external_gene_name']<-'ID'
write.table(all[which(all$TWAS.P.FDR < 0.05),], paste0(outdir,'/results/',opt$gwas,'/twas/',opt$gwas,'_twas_GW_clean_sig.txt'), row.names=F, col.names=T, quote=F)
