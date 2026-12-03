#!/usr/bin/Rscript
# Generic "QTL summary statistics -> SMR BESD" adapter (stage 2, one chromosome).
#
# Everything dataset-specific comes from the panel's registry entry
# (ingest.qtl in panels/registry.yaml); this script has no per-dataset code.
# Input is one chromosome of the source table as split by qtl_fetch.py.
#
#   1. columns    - map source columns -> chr/pos/effect/other allele/probe/b/se/p
#                   (+ optional eaf, maf, sample_size); 'chr' prefixes stripped.
#   2. n_filter   - drop SNP-probe pairs with N < min_fraction_of_max x sample_size
#                   (registry sample_size = the full meta-analysis N).
#   3. id_mapping - pos_alleles: match (chr, BP_<genome_build>, alleles in either
#                   orientation) to the 1KG+HGDP reference and take its rsID - the
#                   ID the LD reference (.bim) and the GWAS use. Unmatched variants
#                   cannot be used by SMR (absent from --bfile) and are dropped.
#   4. freq       - effect-allele frequency for the .esi (column/reference/
#                   maf_oriented_by_ref/none).
#   5. probe_annotation - GENCODE (the dataset's own version): chr, TSS (start
#                   on +, end on -), symbol, strand.
#   6. SMR query file -> `smr --qfile --make-besd` (the route verified to carry
#                   alleles, freq and probe annotation in one pass), then the query
#                   intermediate is deleted.
# Writes <out_prefix>.{besd,esi,epi}, <qc_prefix>.json (per-chr QC counts) and
# <qc_prefix>.top.tsv (per-probe: is its top cis-eQTL SNP in the reference/BESD).
suppressMessages({library(optparse); library(data.table); library(jsonlite)})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--pipeline_dir", type = "character"),
  make_option("--registry", type = "character"),
  make_option("--panel", type = "character"),
  make_option("--chr", type = "integer"),
  make_option("--raw", type = "character", help = "chr<c>.tsv.gz from qtl_fetch.py"),
  make_option("--gencode", type = "character", help = "gencode.v<N>.genes.tsv.gz"),
  make_option("--ref_rds", type = "character", help = "1KG.Phase3.MAF_001.chr<c>.rds"),
  make_option("--smr", type = "character", help = "SMR binary"),
  make_option("--out_prefix", type = "character"),
  make_option("--qc_prefix", type = "character")
)))
options(pipeline_dir = opt$pipeline_dir)
source(file.path(opt$pipeline_dir, "scripts", "functions", "panel_registry.R"))

reg <- load_panel_registry(opt$registry)
e <- Filter(function(x) identical(x$id, opt$panel), reg)[[1]]
q <- e$ingest$qtl
cl <- q$columns
ancestry <- as.character(e$ancestry)
single_pop <- !startsWith(ancestry, "multi:")
qc <- list(panel = opt$panel, chr = opt$chr, freq_source = q$freq, id_mapping = q$id_mapping,
           genome_build = e$genome_build, ancestry = ancestry)

## 1. columns ---------------------------------------------------------------
want <- unlist(cl[c("chr", "pos", "effect_allele", "other_allele", "alleles", "probe",
                    "beta", "se", "p", "eaf", "maf", "sample_size")])
d <- fread(opt$raw, select = unname(want), colClasses = list(character = unname(want[c("chr", "probe")])))
if (nrow(d) == 0L) stop("no rows for chr", opt$chr, " in ", opt$raw)
x <- data.table(chr = as.integer(sub("^chr", "", d[[cl$chr]])), pos = as.integer(d[[cl$pos]]),
                ea = toupper(d[[cl$effect_allele]]), probe = d[[cl$probe]],
                b = as.numeric(d[[cl$beta]]), se = as.numeric(d[[cl$se]]), p = as.numeric(d[[cl$p]]))
if (!is.null(cl$other_allele)) {
  x[, oa := toupper(d[[cl$other_allele]])]
} else {
  al <- tstrsplit(toupper(d[[cl$alleles]]), cl$alleles_sep, fixed = TRUE)
  # 'alleles' lists both alleles; the other allele is whichever is not the effect allele.
  x[, oa := fifelse(al[[1]] == ea, al[[2]], al[[1]])]
}
if (!is.null(cl$eaf)) x[, eaf := as.numeric(d[[cl$eaf]])]
if (!is.null(cl$maf)) x[, maf := as.numeric(d[[cl$maf]])]
if (!is.null(cl$sample_size)) x[, n := as.numeric(d[[cl$sample_size]])]
rm(d); invisible(gc())
x <- x[chr == opt$chr & is.finite(b) & is.finite(se) & se > 0 & is.finite(p)]
x[, vkey := paste(pos, ea, oa, sep = ":")]

qc$n_pairs_input    <- nrow(x)
qc$n_probes_input   <- uniqueN(x$probe)
v <- unique(x[, .(vkey, ea, oa)])
qc$n_variants_input <- nrow(v)
ambig <- function(a1, a2) paste0(a1, a2) %in% c("AT", "TA", "CG", "GC")
qc$n_variants_indel_or_multichar <- sum(nchar(v$ea) != 1L | nchar(v$oa) != 1L)
qc$n_variants_strand_ambiguous   <- sum(nchar(v$ea) == 1L & nchar(v$oa) == 1L & ambig(v$ea, v$oa))

# Each probe's own top cis-eQTL SNP (min p), before any filtering - for the QC
# "% of top cis-eQTL SNPs present in the matched LD reference".
top <- x[order(p), .SD[1L], by = probe, .SDcols = "vkey"]

## 2. n_filter --------------------------------------------------------------
if (!is.null(q$n_filter)) {
  thr <- q$n_filter$min_fraction_of_max * e$sample_size
  drop <- x$n < thr
  qc$n_filter <- list(column = cl$sample_size, min_fraction_of_max = q$n_filter$min_fraction_of_max,
                      reference_max_n = e$sample_size, threshold = thr,
                      observed_max_n = max(x$n), observed_min_n = min(x$n),
                      pairs_removed = sum(drop), pct_pairs_removed = 100 * mean(drop),
                      # variants with no surviving pair (removed from the panel outright)
                      variants_removed = length(setdiff(unique(x$vkey[drop]), x$vkey[!drop])))
  x <- x[!drop]
}

## 3. id_mapping: pos_alleles -> reference rsID -------------------------------
bp_col <- paste0("BP_", e$genome_build)
ref <- readRDS(opt$ref_rds)
if (!bp_col %in% names(ref)) stop("reference lacks ", bp_col)
fcol <- if (single_pop) paste0("REF.FRQ.", ancestry) else NA_character_
ref <- data.table(pos = as.integer(ref[[bp_col]]), rA1 = ref$A1, rA2 = ref$A2, SNP = ref$SNP,
                  rf = if (!is.na(fcol)) as.numeric(ref[[fcol]]) else NA_real_)
# a (pos, allele pair) the reference holds twice is ambiguous -> unusable
k <- paste(ref$pos, pmin(ref$rA1, ref$rA2), pmax(ref$rA1, ref$rA2))
ref <- ref[!(duplicated(k) | duplicated(k, fromLast = TRUE))]
v <- unique(x[, .(vkey, pos, ea, oa)])
m_same <- merge(v, ref, by.x = c("pos", "ea", "oa"), by.y = c("pos", "rA1", "rA2"))[, `:=`(ref_eaf = rf, swapped = FALSE)]
m_swap <- merge(v, ref, by.x = c("pos", "ea", "oa"), by.y = c("pos", "rA2", "rA1"))[, `:=`(ref_eaf = 1 - rf, swapped = TRUE)]
m <- rbind(m_same, m_swap)[, rf := NULL]
# Strand: the reference holds no A/T,C/G SNPs, so matching is on the forward
# strand. A variant that would only match after complementing is counted and
# dropped (a strand/annotation disagreement, not a usable match).
comp <- function(a) chartr("ACGT", "TGCA", a)
um <- v[!vkey %in% m$vkey & nchar(ea) == 1L & nchar(oa) == 1L & !ambig(ea, oa)]
um[, `:=`(cea = comp(ea), coa = comp(oa))]
n_flip <- nrow(merge(um, ref, by.x = c("pos", "cea", "coa"), by.y = c("pos", "rA1", "rA2"))) +
          nrow(merge(um, ref, by.x = c("pos", "cea", "coa"), by.y = c("pos", "rA2", "rA1")))
# one rsID must map to one source variant (else SMR sees a duplicated SNP)
dup_rs <- m$SNP[duplicated(m$SNP)]
qc$alleles <- list(n_variants_post_nfilter = nrow(v),
                   n_matched = nrow(m) - sum(m$SNP %in% dup_rs),
                   n_matched_same_orientation = sum(!m$swapped & !m$SNP %in% dup_rs),
                   n_matched_swapped = sum(m$swapped & !m$SNP %in% dup_rs),
                   n_strand_flip_only_dropped = n_flip,
                   n_duplicate_rsid_dropped = sum(m$SNP %in% dup_rs))
m <- m[!SNP %in% dup_rs]
x <- merge(x, m[, .(vkey, SNP, ref_eaf)], by = "vkey")
qc$n_variants_in_ld_ref <- nrow(m)
qc$pct_variants_in_ld_ref <- 100 * nrow(m) / qc$n_variants_input

## 4. freq ----------------------------------------------------------------
x[, Freq := switch(q$freq,
  column              = eaf,
  reference           = ref_eaf,
  maf_oriented_by_ref = fifelse(abs(maf - ref_eaf) <= abs((1 - maf) - ref_eaf), maf, 1 - maf),
  none                = NA_real_)]
# SMR rejects a frequency of exactly 0 or 1 ("Allele frequency should be between
# 0 and 1"). With freq 'reference' that happens for variants monomorphic in the
# panel population's reference (present only because they segregate elsewhere);
# such a SNP is uninformative in that LD panel. Write NA (SMR accepts it and
# skips the eQTL leg of its frequency check for that SNP) and count it.
bad_f <- !is.na(x$Freq) & (x$Freq <= 0 | x$Freq >= 1)
qc$n_variants_freq_0_or_1_set_na <- uniqueN(x$SNP[bad_f])
x[bad_f, Freq := NA_real_]
# Frequency agreement with the reference (one row per variant). With freq
# 'reference' the .esi equals the reference by construction, so the dataset's
# own frequency (EAF, else folded MAF vs the folded reference) is what is
# compared - informational, the SMR eQTL-vs-reference check is then vacuous.
fv <- unique(x[, c("SNP", "ref_eaf", intersect(c("eaf", "maf"), names(x))), with = FALSE])
if (single_pop && nrow(fv)) {
  dd <- if ("eaf" %in% names(fv)) abs(fv$eaf - fv$ref_eaf) else
        if ("maf" %in% names(fv)) abs(fv$maf - pmin(fv$ref_eaf, 1 - fv$ref_eaf)) else NULL
  if (!is.null(dd)) qc$freq_vs_ref <- list(
    compared = if ("eaf" %in% names(fv)) "dataset EAF vs reference EAF" else "dataset MAF vs reference MAF (folded)",
    n = sum(!is.na(dd)), n_diff_gt_0.2 = sum(dd > 0.2, na.rm = TRUE),
    pct_diff_gt_0.2 = 100 * mean(dd > 0.2, na.rm = TRUE), median_abs_diff = median(dd, na.rm = TRUE))
}

## 5. probe annotation (GENCODE) ---------------------------------------------
g <- fread(opt$gencode)
pr <- unique(x[, .(probe)])[, gid := sub("\\..*$", "", probe)]
pr <- merge(pr, g[, .(gid = gene_id_nover, gchr = chr, tss, gene_name, strand)], by = "gid", all.x = TRUE)
qc$n_probes_unannotated_dropped <- sum(is.na(pr$tss))
pr <- pr[!is.na(tss)]
x <- merge(x, pr[, .(probe, gchr, tss, gene_name, strand)], by = "probe")

## 6. SMR query -> BESD -----------------------------------------------------
qf <- x[, .(SNP, Chr = chr, BP = pos, A1 = ea, A2 = oa, Freq = signif(Freq, 6), Probe = probe,
            Probe_Chr = gchr, Probe_bp = tss, Gene = gene_name, Orientation = strand,
            b = signif(b, 7), se = signif(se, 7), p = signif(p, 7))]
setorder(qf, Probe_bp, Probe, BP)
qpath <- paste0(opt$out_prefix, ".query.tmp")
fwrite(qf, qpath, sep = "\t", quote = FALSE, na = "NA")
rc <- system2(opt$smr, c("--qfile", qpath, "--make-besd", "--out", opt$out_prefix))
unlink(c(qpath, paste0(opt$out_prefix, ".summary")))
if (rc != 0L || !all(file.exists(paste0(opt$out_prefix, c(".besd", ".esi", ".epi")))))
  stop("smr --make-besd failed for chr", opt$chr)

qc$n_pairs_besd    <- nrow(qf)
qc$n_probes_besd   <- uniqueN(qf$Probe)
qc$n_variants_besd <- uniqueN(qf$SNP)

top[, `:=`(top_in_ld_ref = vkey %in% m$vkey,
           top_in_besd   = paste(probe, vkey) %in% paste(x$probe, x$vkey))]
fwrite(top[, .(probe, top_in_ld_ref, top_in_besd)], paste0(opt$qc_prefix, ".top.tsv"), sep = "\t")
write_json(qc, paste0(opt$qc_prefix, ".json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(toJSON(qc, auto_unbox = TRUE, pretty = TRUE, digits = 6), "\n")
