#!/usr/bin/Rscript
# Split the GenoUtils-cleaned sumstats by how each analysis can use strand-ambiguous (A/T, C/G)
# variants. Run inside sumstat_prep_i, straight after the cleaner.
#
#   <prefix>.incl_ambig.gz   all variants        -> strand-insensitive analyses (Manhattan/QQ,
#                                                   lost signals, clumping, locus plots, MAGMA, PoPS)
#   <prefix>.finemap.gz      non-ambiguous, plus  -> COJO and SuSiE fine-mapping (signed effects
#                            ambiguous variants      against our own LD reference)
#                            whose strand was
#                            established (if --ambig_finemap T)
#   <prefix>.gz              non-ambiguous only   -> everything else, incl. analyses aligned to
#   <prefix>.munged.sumstats.gz                      external data of uncertain strand (SMR, FUSION,
#                                                    LDSC, SumHer, SBayesRC)
#
# <prefix>.strand_check.json (written by the GenoUtils cleaner with --ambig_strand_resolve T)
# gains ambig_finemap and n_ambig_in_finemap; it is created with call "not_assessed" if absent.

suppressMessages(library("optparse"))
option_list = list(
  make_option("--prefix", action="store", default=NA, type='character',
              help="Cleaner output prefix, e.g. <outdir>/results/<gwas>/gwas_sumstat/<gwas>.cleaned [required]"),
  make_option("--ambig_finemap", action="store", default='T', type='character',
              help="Include strand-established ambiguous variants in the COJO/fine-mapping sumstats (T/F) [default T]")
)
opt = parse_args(OptionParser(option_list=option_list))

library(data.table)
library(jsonlite)

ambig_finemap <- toupper(opt$ambig_finemap) %in% c('T', 'TRUE')

is_ambig <- function(a1, a2){
  p <- paste0(a1, a2)
  p %in% c('AT', 'TA', 'CG', 'GC')
}

# Write via a temporary file and rename, so a failure never leaves a half-written output.
write_gz <- function(dt, path){
  tmp <- paste0(path, '.tmp.gz')
  fwrite(dt, tmp, sep = '\t', na = 'NA', quote = FALSE)
  invisible(file.rename(tmp, path))
}

ss <- fread(paste0(opt$prefix, '.gz'))
ambig <- is_ambig(ss$A1, ss$A2)
has_ok <- 'AMBIG_STRAND_OK' %in% names(ss)
strand_ok <- if(has_ok) as.logical(ss$AMBIG_STRAND_OK) else rep(FALSE, nrow(ss))
strand_ok[is.na(strand_ok)] <- FALSE
if(has_ok) ss[, AMBIG_STRAND_OK := NULL]

finemap_keep <- !ambig | (ambig_finemap & strand_ok)

write_gz(ss, paste0(opt$prefix, '.incl_ambig.gz'))
write_gz(ss[finemap_keep], paste0(opt$prefix, '.finemap.gz'))
write_gz(ss[!ambig], paste0(opt$prefix, '.gz'))

munged_path <- paste0(opt$prefix, '.munged.sumstats.gz')
n_munged_ambig <- NA
if(file.exists(munged_path)){
  munged <- fread(munged_path)
  m_ambig <- is_ambig(munged$A1, munged$A2)
  n_munged_ambig <- sum(m_ambig)
  if(n_munged_ambig > 0) write_gz(munged[!m_ambig], munged_path)
}

json_path <- paste0(opt$prefix, '.strand_check.json')
sc <- if(file.exists(json_path)) fromJSON(json_path) else list(call = 'not_assessed')
sc <- lapply(sc, function(v) if(is.null(v)) NA else v)  # JSON null -> NA, written back as null
sc$ambig_finemap <- ambig_finemap
sc$n_ambig_cleaned <- sum(ambig)
sc$n_ambig_in_finemap <- sum(ambig & finemap_keep)
writeLines(toJSON(sc, auto_unbox = TRUE, pretty = TRUE, na = 'null', digits = NA), json_path)

cat('Strand call: ', sc$call, '\n', sep = '')
cat(sum(ambig), ' strand-ambiguous variants of ', nrow(ss), ' retained in ', opt$prefix, '.incl_ambig.gz (strand-insensitive analyses).\n', sep = '')
cat(sum(ambig & finemap_keep), ' strand-ambiguous variants included in ', opt$prefix, '.finemap.gz (COJO / fine-mapping; ambig_finemap = ', ambig_finemap, ').\n', sep = '')
cat(sum(!ambig), ' non-ambiguous variants written to ', opt$prefix, '.gz; ', n_munged_ambig, ' ambiguous variants removed from the munged sumstats.\n', sep = '')
