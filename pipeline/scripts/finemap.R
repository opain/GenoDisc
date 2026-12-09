#!/usr/bin/Rscript
suppressMessages(library("optparse"))

option_list = list(
  make_option("--gwas", action="store", default=NA, type='character',
              help="Name of GWAS [required]"),
  make_option("--chr", action="store", default=NA, type='character',
              help="chromosome number [required]"),
  make_option("--population", action="store", default='EUR', type='character',
              help="GWAS population code; selects the ancestry-matched LD reference panel [default EUR]"),
  make_option("--config_file", action="store", default=NA, type='character',
              help="Path to config file [required]")
)

option_list <- c(option_list, list(
  make_option("--pipeline_dir", action="store", default=NA, type="character",
              help="Path to the pipeline directory [required]")
))

opt = parse_args(OptionParser(option_list=option_list))
options(pipeline_dir = opt$pipeline_dir)

library(data.table)
library(susieR)
source(file.path(opt$pipeline_dir, 'scripts', 'functions', 'utils_functions.R'))

# Read in config file
config<-readLines(opt$config_file)

# Identify outdir
outdir<-gsub('outdir: ','', config[grepl('outdir: ',config)])
resdir <- read_param(config = opt$config_file, param = 'resdir', return_obj = F)

# Read in the sumstats
ss<-fread(paste0(outdir,'/results/',opt$gwas,'/gwas_sumstat/',opt$gwas,'.cleaned.finemap.gz'))
ss<-ss[ss$CHR == opt$chr,]

if(!any(names(ss) == 'BETA')){
  ss$BETA<-log(ss$OR)
}

ss$Z<--qnorm(ss$P/2)
ss$Z<-ss$Z*sign(ss$BETA)

# Read in list of lead GW sig variants
lead<-fread(paste0(outdir,'/results/',opt$gwas,'/clump/',opt$gwas,'.GW.clump.clean.csv'))
lead<-lead[lead$P < 5e-8,]
lead<-lead[lead$CHR == opt$chr,]

# Skip MHC on chr6 (GRCh37 26-34 Mb). The extended LD here makes SuSiE
# unstable and was the trigger for past OOM kills on this rule.
if(opt$chr == "6"){
  n_pre<-nrow(lead)
  lead<-lead[!(lead$BP > 26e6 & lead$BP < 34e6),]
  cat("chr6 leads before MHC filter:", n_pre, "; after:", nrow(lead), "\n")
}

if(nrow(lead) == 0){
  file.create(paste0(outdir,'/results/',opt$gwas,'/checks/',opt$gwas,'.chr',opt$chr,'.finemap.done'))
  q()
}

lead$NearestGene<-NULL

# Read in reference SNP data to match alleles
bim<-fread(paste0(resdir, '/data/1kg_hgdp/1KG.Phase3.',opt$population,'.MAF_001.chr',opt$chr,'.bim'))

# Flip sumstat Z to match alleles across gwas and reference
ss_bim_match<-merge(ss, bim, by.x=c('SNP','A1','A2'), by.y=c('V2','V5','V6'))
ss_bim_swap<-merge(ss, bim, by.x=c('SNP','A1','A2'), by.y=c('V2','V6','V5'))

ss<-ss[ss$SNP %in% ss_bim_match$SNP | ss$SNP %in% ss_bim_swap$SNP,] 
ss$Z[ss$SNP %in% ss_bim_swap$SNP]<- -ss$Z[ss$SNP %in% ss_bim_swap$SNP]

finemap_dir <- paste0(outdir,'/results/',opt$gwas,'/finemap')
dir.create(finemap_dir, recursive = T)

# Remove stale per-lead files for this chromosome so leads dropped from the current
# clump file do not persist and pollute downstream summaries.
stale_pattern <- paste0('^', opt$gwas, '\\.chr', opt$chr, '\\..*\\.(rds|png|ld|log|snp_for_ld\\.txt|ld_to_lead\\.csv)$')
stale_files <- list.files(finemap_dir, pattern = stale_pattern, full.names = TRUE)
keep_prefixes <- paste0(opt$gwas, '.chr', opt$chr, '.', lead$SNP, '.')
if(length(stale_files) > 0){
  stale_basenames <- basename(stale_files)
  keep <- vapply(stale_basenames, function(b) any(startsWith(b, keep_prefixes)), logical(1))
  to_remove <- stale_files[!keep]
  if(length(to_remove) > 0) file.remove(to_remove)
}

for(loc in 1:nrow(lead)){
  # Identify variants within 500kb of lead variants
  ss_subset<-ss[ss$BP > lead$BP[loc] - 5e5 & ss$BP < lead$BP[loc] + 5e5,]
  ss_subset<-ss_subset[order(ss_subset$CHR, ss_subset$BP),]
  write.table(ss_subset$SNP, paste0(outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.snp_for_ld.txt'), col.names=F, row.names=F, quote=F)
  
  # Calculate LD matrix for variants surrounding lead variants
  system(paste0('plink --bfile ',resdir,'/data/1kg_hgdp/1KG.Phase3.',opt$population,'.MAF_001.chr',opt$chr,' --extract ',outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.snp_for_ld.txt --r square --out ',outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc]))
  
  ld<-as.matrix(fread(paste0(outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.ld')))
  dimnames(ld)<-list(ss_subset$SNP, ss_subset$SNP)
  
  ld[lower.tri(ld)] <- t(ld)[lower.tri(ld)]
  ld<-ld[match(ss_subset$SNP, rownames(ld)),match(ss_subset$SNP, colnames(ld))]

  # Drop variants whose reference-LD row/col is NA (plink leaves NA for e.g.
  # variants monomorphic in the reference panel). susie_rss() errors outright on
  # any NA in the LD (XtX) matrix - previously this silently skipped the whole
  # lead's fine-mapping. Drop the offending variants from both the LD matrix and
  # the Z vector so they stay aligned; NA is symmetric, so dropping bad rows and
  # their columns clears every NA.
  bad_ld <- apply(ld, 1, function(r) any(is.na(r)))
  if(any(bad_ld)){
    cat("Lead", lead$SNP[loc], ": dropping", sum(bad_ld),
        "of", length(bad_ld), "variant(s) with NA reference LD before SuSiE.\n")
    ld<-ld[!bad_ld, !bad_ld, drop = FALSE]
    ss_subset<-ss_subset[!bad_ld, ]
  }

  # Persist r^2 to the lead variant (reuses the LD matrix already in memory) for
  # the locus-plot association panel. locus = lead SNP; one row per locus SNP.
  if(lead$SNP[loc] %in% rownames(ld)){
    r2_lead<-ld[lead$SNP[loc], ]^2
    write.csv(data.frame(locus = lead$SNP[loc], SNP = names(r2_lead), r2 = as.numeric(r2_lead)),
              paste0(outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.ld_to_lead.csv'),
              row.names = FALSE, quote = FALSE)
  }

  skip_to_next<-F
  tryCatch(fitted_rss <- susie_rss(ss_subset$Z, ld, L = 10),
           error = function(e){skip_to_next <<- TRUE; cat("Lead", lead$SNP[loc], ": susie_rss L=10 failed -", conditionMessage(e), "\n")})

  print(skip_to_next)

  if(skip_to_next == F){
    saveRDS(fitted_rss, file = paste0(outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.rds'))
  }

  # Run finemapping with L=1 (single causal variant), thereby being robust to LD misspecification.
  skip_to_next<-F
  tryCatch(fitted_rss_L1 <- susie_rss(ss_subset$Z, ld, L = 1),
           error = function(e){skip_to_next <<- TRUE; cat("Lead", lead$SNP[loc], ": susie_rss L=1 failed -", conditionMessage(e), "\n")})

  print(skip_to_next)

  if(skip_to_next == F){
    saveRDS(fitted_rss_L1, file = paste0(outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.L1.rds'))
  }
  
  system(paste0('rm ',outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.ld'))
  system(paste0('rm ',outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.log'))
  system(paste0('rm ',outdir,'/results/',opt$gwas,'/finemap/',opt$gwas,'.chr',opt$chr,'.',lead$SNP[loc],'.snp_for_ld.txt'))
}

file.create(paste0(outdir,'/results/',opt$gwas,'/checks/',opt$gwas,'.chr',opt$chr,'.finemap.done'))
