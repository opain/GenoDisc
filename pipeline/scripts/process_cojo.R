#!/usr/bin/Rscript
suppressMessages(library("optparse"))

option_list = list(
  make_option("--gwas", action="store", default=NA, type='character',
              help="Name of GWAs [required]"),
  make_option("--config_file", action="store", default=NA, type='character',
              help="Path to config file [required]"),
  make_option("--method", action="store", default='gcta', type='character',
              help="COJO method whose outputs to process: 'gcta' (GCTA-COJO, default) or 'manc' (Manc-COJO)")
)

option_list <- c(option_list, list(
  make_option("--pipeline_dir", action="store", default=NA, type="character",
              help="Path to the pipeline directory [required]")
))

opt = parse_args(OptionParser(option_list=option_list))
options(pipeline_dir = opt$pipeline_dir)

# Method-specific locations. GCTA-COJO (default) and Manc-COJO write the same
# file shapes into different subdirs with different status side-car / output
# basenames; everything else (reading SNP+pJ from .jma.cojo, the clean table,
# nearest-gene annotation) is identical. Default 'gcta' reproduces prior behaviour.
method <- if(is.na(opt$method)) 'gcta' else opt$method
if(!method %in% c('gcta','manc')){
  stop(paste0("--method must be 'gcta' or 'manc' (got '", method, "')"))
}
cojo_subdir <- if(method == 'manc') 'manc_cojo' else 'cojo'
status_suffix <- if(method == 'manc') '.manc_cojo.status' else '.cojo.status'
out_infix <- if(method == 'manc') 'manc_cojo' else 'cojo'

library(data.table)
source(file.path(opt$pipeline_dir, 'scripts', 'functions', 'utils_functions.R'))

# Read in config file
config<-readLines(opt$config_file)

# Identify outdir
outdir<-gsub('outdir: ','', config[grepl('outdir: ',config)])
resdir <- read_param(config = opt$config_file, param = 'resdir', return_obj = F)

# Read in the sumstats
ss<-fread(paste0(outdir,'/results/',opt$gwas,'/gwas_sumstat/',opt$gwas,'.cleaned.finemap.gz'))

# Read in COJO results, and classify each chromosome's COJO status.
# The per-chromosome rule writes a status side-car:
#  - GCTA-COJO: "ok" (succeeded, with or without signals) or "reference_too_small"
#    (GCTA aborted with "too many SNPs" because the independent signals outnumber the
#    LD reference sample size, so NO .jma.cojo is produced).
#  - Manc-COJO: "ok", or "exceeds_reference_n" (selected signals reach the reference
#    sample size - GCTA's abort condition - but Manc-COJO keeps going, so the .jma.cojo
#    IS produced and its results are retained; the chromosome is flagged, not dropped).
# A chromosome that produced a .jma.cojo has genome-wide independent signals; "ok" with
# no .jma.cojo means no signal.
cojo_res<-NULL
cojo_status<-NULL
for(i in 1:22){
  jma<-paste0(outdir,'/results/',opt$gwas,'/',cojo_subdir,'/',opt$gwas,'_chr',i,'.jma.cojo')
  sf<-paste0(outdir,'/results/',opt$gwas,'/',cojo_subdir,'/',opt$gwas,'_chr',i,status_suffix)
  status_word<-if(file.exists(sf)) trimws(readLines(sf, warn=FALSE)[1]) else NA

  if(!is.na(status_word) && status_word == 'reference_too_small'){
    chr_status<-'reference_too_small'
  } else if(!is.na(status_word) && status_word == 'exceeds_reference_n'){
    chr_status<-'exceeds_reference_n'
  } else if(file.exists(jma)){
    chr_status<-'ok_with_signals'
  } else if(!is.na(status_word) && status_word == 'ok'){
    chr_status<-'ok_no_signals'
  } else {
    chr_status<-'not_run'
  }
  cojo_status<-rbind(cojo_status, data.frame(chr=i, status=chr_status, stringsAsFactors=FALSE))

  if(file.exists(jma)){
    tmp<-fread(jma)
    cojo_res<-rbind(cojo_res, tmp)
  }
}

# Always record the per-chromosome status so packaging/Shiny can report which chromosomes
# (if any) could not be analysed.
write.csv(cojo_status, paste0(outdir,'/results/',opt$gwas,'/',cojo_subdir,'/',opt$gwas,'.GW.',out_infix,'.status.csv'), row.names=F, quote=F)

# Make table with original sumstats but containing only independent associations from COJO.
# BETA/SE/P stay the MARGINAL GWAS statistics; the COJO joint effect (bJ), its SE (bJ_se) and
# joint p-value (pJ) are added alongside, plus LD_r where the engine writes it (GCTA-COJO
# does, Manc-COJO doesn't). When no chromosome produced any independent signal (all failed,
# or none significant), emit a valid 0-row table so downstream never breaks.
joint_cols<-c('bJ','bJ_se','pJ','LD_r')
if(is.null(cojo_res) || nrow(cojo_res) == 0){
  ss_subset<-ss[0]
  for(cc in c('bJ','bJ_se','pJ')) ss_subset[[cc]]<-numeric(0)
} else {
  # The engine can report a SNP against the other allele (GCTA column refA, Manc-COJO A1),
  # so express bJ per copy of the sumstats' A1, as BETA is.
  cojo_allele<-intersect(c('refA','A1'), names(cojo_res))[1]
  cojo_join<-cojo_res[,c('SNP',cojo_allele,intersect(joint_cols, names(cojo_res))),with=F]
  setnames(cojo_join, cojo_allele, 'cojo_A1')
  ss_subset<-merge(ss, cojo_join, by='SNP')
  flip<-ss_subset$cojo_A1 == ss_subset$A2
  ss_subset$bJ[flip]<- -ss_subset$bJ[flip]
  ss_subset$cojo_A1<-NULL
}

# Tidy table
keep_cols<-c('CHR','BP','SNP','A1','A2','OR','BETA','SE','P',joint_cols,'INFO','FREQ','REF.FREQ','N')
ss_subset<-ss_subset[,names(ss_subset) %in% keep_cols, with=F]
col_order<-match(keep_cols, names(ss_subset))
col_order<-col_order[!is.na(col_order)]
ss_subset<-ss_subset[,col_order,with=F]

# Insert nearest gene information
biomart<-read.delim(paste0(resdir, '/data/biomart/biomart_genes_grch37.tsv'), stringsAsFactors=FALSE)
Genes<-biomart[,c('external_gene_name','chromosome_name','start_position','end_position')]
Genes<-Genes[!duplicated(Genes),]

window<-50000

for(i in seq_len(nrow(ss_subset))){
  Genes_i<-Genes[Genes$start_position < (ss_subset$BP[i] + window) & Genes$end_position > (ss_subset$BP[i] - window) & Genes$chromosome_name == ss_subset$CHR[i],]
  if(nrow(Genes_i) != 0){
    gene_string<-NULL
    for(j in 1:nrow(Genes_i)){
      if(ss_subset$BP[i] > Genes_i$start_position[j] & ss_subset$BP[i] < Genes_i$end_position[j]){
        gene_string<-rbind(gene_string, data.frame(ID=Genes_i$external_gene_name[j],
                                                   Dist=0,
                                                   Pos=NA))
      }
      if(ss_subset$BP[i] < Genes_i$start_position[j]){
        gene_string<-rbind(gene_string, data.frame(ID=Genes_i$external_gene_name[j],
                                                   Dist=abs(ss_subset$BP[i] - Genes_i$start_position[j]),
                                                   Pos='-'))
      }
      if(ss_subset$BP[i] > Genes_i$end_position[j]){
        gene_string<-rbind(gene_string, data.frame(ID=Genes_i$external_gene_name[j],
                                                   Dist=abs(ss_subset$BP[i] - Genes_i$end_position[j]),
                                                   Pos='+'))
      }
    }
    gene_string$Text<-paste0(gene_string$ID, " (", gene_string$Pos, round(gene_string$Dist/1000,2),"kb)")
    gene_string$Text[gene_string$Dist == 0]<-as.character(gene_string$ID[gene_string$Dist == 0])
    gene_string<-gene_string[order(gene_string$Dist),]
    ss_subset$NearestGene[i]<-paste(gene_string$Text, collapse=', ')
  } else {
    ss_subset$NearestGene[i]<-'None'
  }
}

# On an empty table the nearest-gene loop above was skipped, so ensure the column still exists.
if(!('NearestGene' %in% names(ss_subset))) ss_subset$NearestGene<-character(0)

# Companion NearestGeneProteinCoding column (same rules as process_clump.R), so
# the viewer's "Restrict nearest gene to protein-coding genes" option also works
# for COJO. Prefer gene_biotype on the biomart table, else gene_locations.tsv.
Genes_pc<-NULL
if('gene_biotype' %in% names(biomart)){
  Genes_pc<-biomart[biomart$gene_biotype == 'protein_coding',
                    c('external_gene_name','chromosome_name','start_position','end_position')]
} else {
  loc_path<-paste0(resdir, '/data/biomart/gene_locations.tsv')
  if(file.exists(loc_path)){
    loc<-read.delim(loc_path, stringsAsFactors=FALSE)
    loc<-loc[!is.na(loc$gene_biotype) & loc$gene_biotype == 'protein_coding',]
    Genes_pc<-loc[,c('external_gene_name','chromosome_name','start_position','end_position')]
  }
}
if(!is.null(Genes_pc)){
  Genes_pc<-Genes_pc[!duplicated(Genes_pc),]
  pc_string<-function(bp, chr){
    gi<-Genes_pc[Genes_pc$start_position < (bp + window) & Genes_pc$end_position > (bp - window) & Genes_pc$chromosome_name == chr,]
    if(nrow(gi) == 0) return('None')
    inside<-bp > gi$start_position & bp < gi$end_position
    dist<-ifelse(inside, 0, ifelse(bp < gi$start_position, gi$start_position - bp, bp - gi$end_position))
    txt<-ifelse(dist == 0, gi$external_gene_name,
                paste0(gi$external_gene_name, " (", ifelse(bp < gi$start_position, '-', '+'), round(dist/1000,2), "kb)"))
    paste(txt[order(dist)], collapse=', ')
  }
  ss_subset$NearestGeneProteinCoding<-vapply(seq_len(nrow(ss_subset)),
    function(i) pc_string(ss_subset$BP[i], ss_subset$CHR[i]), character(1))
}

# Write out results
write.csv(ss_subset, paste0(outdir,'/results/',opt$gwas,'/',cojo_subdir,'/',opt$gwas,'.GW.',out_infix,'.clean.csv'), row.names=F, quote=T)



