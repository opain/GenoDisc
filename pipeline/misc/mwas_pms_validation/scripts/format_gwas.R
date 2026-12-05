#!/usr/bin/env Rscript
# Format a downloaded GWAS to GenoDisc's standard columns
# (SNP CHR BP A1 A2 FREQ BETA SE P N; BETA and FREQ refer to A1, hg19).
# Usage: Rscript format_gwas.R <type> <in> <out> [neale_variants.tsv.bgz | ref_bim_prefix]
#   neale  : Neale UKB round 2 additive tsv (beta = ALT); 4th arg = variants.tsv.bgz
#   glgc   : GLGC 2013 joint GWAS (beta = A1)
#   giant  : GIANT 2015 BMI / 2014 height (beta = A1; no positions); 4th arg = plink .bim prefix (…chr)
#   pulit  : Pulit 2019 GIANT+UKB WHR (beta = Tested_Allele)
suppressMessages(library(data.table))
a <- commandArgs(TRUE)
type <- a[1]; f <- a[2]; out <- a[3]

x <- switch(type,
  neale = {
    g <- fread(cmd = paste("zcat", f), select = c("variant", "low_confidence_variant", "n_complete_samples", "beta", "se", "pval"))
    v <- fread(cmd = paste("zcat", a[4]), select = c("variant", "chr", "pos", "ref", "alt", "rsid", "AF", "info"))
    g <- merge(g[low_confidence_variant == FALSE], v[info >= 0.8], by = "variant")
    g[, .(SNP = rsid, CHR = as.character(chr), BP = pos, A1 = alt, A2 = ref, FREQ = AF,
          BETA = beta, SE = se, P = pval, N = n_complete_samples)]
  },
  glgc = {
    g <- fread(f)
    p <- tstrsplit(sub("^chr", "", g$SNP_hg19), ":", fixed = TRUE)
    g[, .(SNP = rsid, CHR = p[[1]], BP = as.integer(p[[2]]), A1 = toupper(A1), A2 = toupper(A2),
          FREQ = Freq.A1.1000G.EUR, BETA = beta, SE = se, P = `P-value`, N = N)]
  },
  giant = {
    g <- fread(f)
    setnames(g, c("MarkerName", "Allele1", "Allele2", "Freq.Allele1.HapMapCEU", "SE"),
             c("SNP", "A1", "A2", "Freq1.Hapmap", "se"), skip_absent = TRUE)   # GIANT 2014 height names
    bim <- rbindlist(lapply(1:22, function(c) fread(paste0(a[4], c, ".bim"), select = c(1, 2, 4),
                                                     col.names = c("CHR", "SNP", "BP"))))
    g <- merge(g, bim[!duplicated(SNP)], by = "SNP")
    g[, .(SNP, CHR = as.character(CHR), BP, A1 = toupper(A1), A2 = toupper(A2), FREQ = Freq1.Hapmap,
          BETA = b, SE = se, P = p, N = N)]
  },
  pulit = {
    g <- fread(f)
    g[, .(SNP = sub(":.*", "", SNP), CHR = as.character(CHR), BP = POS, A1 = Tested_Allele, A2 = Other_Allele,
          FREQ = Freq_Tested_Allele, BETA = BETA, SE = SE, P = P, N = N)]
  },
  stop("unknown type ", type))

x <- x[CHR %in% as.character(1:22) & grepl("^rs[0-9]+$", SNP) & !is.na(P) & !is.na(BETA) & SE > 0]
x <- x[!duplicated(SNP)]
fwrite(x, out, sep = "\t")
cat(type, basename(f), "rows written:", nrow(x), " median N:", median(x$N), "\n")
