# MWAS with MIMOSA whole-blood DNAm models (`mwas_mimosa`) — INTERNAL / EXPERIMENTAL

Methylome-wide association study (MWAS): GWAS summary statistics are combined
with SNP-based DNA-methylation prediction models to test genetically predicted
CpG methylation in whole blood against the trait. **Internal and experimental**:
not exposed in the web app, not in the results bundle, report or viewer.

| | |
|---|---|
| Flag | `mwas_mimosa: F` (default). Run with `snakemake mwas_mimosa_all --config mwas_mimosa=T …` |
| Models | MIMOSA (Melton et al. 2024), whole blood, Illumina 450K CpGs |
| Training data | GoDMC EUR summary-level mQTL (n = 27,750); test R² in Framingham |
| Ancestry | **EUR only** — non-EUR GWAS in the list are skipped (as for rG/GCSC, via `gwas_list_df_eur`) with a notice; error if no GWAS is EUR |
| Genome build | hg19, rsID-keyed; CpG positions from MIMOSA's 450K annotation file |
| Models available | 123,365 CpG files → **92,244 converted** (31,120 max test R² ≤ 0.005; 1 malformed) |
| LD reference | GenoDisc dense EUR `1KG.Phase3.EUR.MAF_001.fusion.chr*` (retains 84.8% of non-zero-weight SNPs; the HapMap3 ref keeps 19.9%) |
| Test | FUSION weighted z-score (`FUSION.assoc_test.R`), no COLOC |
| Multiple testing | Bonferroni and BH FDR over the tested CpGs of **this MWAS only** (not pooled with TWAS) |
| Outputs | `results/{gwas}/mwas/mimosa/{gwas}_mwas_mimosa.txt.gz`, `.dropped.tsv`, `.summary.tsv` |

## How it works
1. `prep_mimosa_weights` downloads `MIMOSA-Models.zip` from Zenodo
   [8400313](https://zenodo.org/records/8400313) (md5 `2a4be3b8af1ca1d489e8e2df8fba515e`)
   and `IlluminaHumanMethylation450kanno.rds` from the MIMOSA GitHub repo at commit
   `989e369` (md5 `8f7eafe1d537ac03bb2460c531b2d3b1`), checks both md5s, and runs
   `scripts/prep_mimosa.R`, which writes one FUSION `.wgt.RDat` per CpG plus
   `MIMOSA.BLOOD.DNAM.pos`, `.models.tsv` and `.dropped.tsv` to
   `{resdir}/data/mwas_weights/MIMOSA.BLOOD.DNAM/`. Kept out of
   `fusion_snp_weights/` and the panel registry so no TWAS step can pick it up.
   Footprint: 92,244 files, 409 MB; the 3.5 GB zip is deleted after conversion.
2. `run_mwas_mimosa` runs `FUSION.assoc_test.R` per GWAS × chromosome.
3. `combine_mwas_mimosa` (`scripts/combine_mwas_mimosa.R`) merges the chromosomes
   (including FUSION's separate `.MHC` file for chr6 26–34 Mb, flagged `MHC`), adds
   the model metadata, computes `MWAS_P_BONF` and `MWAS_FDR`, and accounts for every
   CpG model: tested, dropped at prep, or skipped by FUSION (reason parsed from its log).

**Model selection (mirrors MIMOSA's `p_Union`).** Each file has five models
(ElNet, MNet, SCAD, MCP, LASSO), each with its own test R². The model with the
highest test R² is used (first on ties). The CpG is dropped if that R² ≤ 0.005,
the model is flagged unsatisfactory, any |weight| ≥ 10, or all weights are 0.
Only the chosen model is written to the `.wgt.RDat` (a single `wgt.matrix`
column `mimosa_<method>`), so FUSION cannot pick another. MIMOSA's ACAT
combination across models is not implemented.

**FUSION encoding.** `cv.performance` rows `rsq` (= test R²) and `pval` (= NA);
`hsq` is set to NA (FUSION would otherwise carry over the previous file's value).
The installed FUSION has no `--hsq_p` filter, so no CpG is dropped by heritability.

## Differences from MIMOSA's own script (`MIMOSA-MWAS.R`) — deliberate
- **LD-reference allele alignment.** MIMOSA flips GWAS Z to the weight allele but
  never aligns the LD reference to it; with GenoDisc's reference 25.5% of
  weight SNPs are coded the other way round, giving wrongly-signed LD entries and a
  wrong z variance (e.g. cg02340395: MIMOSA z −8.62 vs −3.07 when aligned). FUSION aligns.
- **Missing GWAS SNPs** are imputed from LD (FUSION, as for TWAS: ≤ 50% missing,
  imputation r² ≥ 0.7); MIMOSA uses only SNPs present in the GWAS.
- **CpGs with one usable SNP** are tested (MIMOSA requires ≥ 2).
- **Strand-ambiguous SNPs** (median 14% of non-zero-weight SNPs, ~11% of weight
  variance) are unavailable: FUSION drops them, and GenoDisc does not pass them to
  analyses aligning effects to external weights (and references before v1.10.0
  exclude them); MIMOSA's authors used a full 1000G reference.
- MIMOSA's published run also used an unpublished author-local prefilter
  directory; we test every CpG passing the documented R² rule.
- One model file (`cg02152968`) is internally inconsistent (597 weights for a
  244-row SNP table; SNPs on chr20, CpG on chr1) and is dropped as `malformed_model`.

## Output columns (`{gwas}_mwas_mimosa.txt.gz`)
`CpG, CHR, POS` (hg19) · `MODEL` (elnet/mnet/scad/mcp/lasso) · `TEST_R2` ·
`NSNP` (weight SNPs in the LD reference) · `NWGT` (non-zero weights used) ·
`MWAS_Z, MWAS_P` · `MWAS_P_BONF, MWAS_FDR` (within MWAS) · `MHC`.
`.dropped.tsv`: `CpG, stage (weight_prep|fusion), reason`. `.summary.tsv`: counts per reason.

## Validation (2026-12-04)
`snakemake mwas_mimosa_all --configfile config.yaml tests/config_test.yaml --config mwas_mimosa=T`
(COAD01chr22, resdir `resources/v-dense`). The rule output was compared with MIMOSA's own
`MIMOSA-MWAS.R` (path-only patches) run on the identical munged sumstats and the same dense
EUR reference. z for MIMOSA was rebuilt from `p_Union` and the sign of its (un-normalised) `z_*`.

| | both tested | cor(z) | max abs Δz | median abs Δz |
|---|---|---|---|---|
| vs stock MIMOSA-MWAS.R | 1,851 | 0.888 | 14.1 | 0.068 |
| vs MIMOSA + LD-ref allele alignment (3-line fix) | 1,851 | 0.99979 | 0.648 | 2.6e-6 |
| … CpGs with no imputed GWAS SNP (n = 1,602) | 1,602 | 1.0000000 | 5.0e-6 | — |

- All 117 CpGs with abs Δz > 1e-4 vs aligned MIMOSA have ≥1 weight SNP missing from the GWAS
  that FUSION imputes; none unexplained. Model choice and R² identical for 100%.
- Only in GenoDisc: `cg13497074` (1 overlapping SNP; MIMOSA requires ≥ 2). Untested by both: 7
  CpGs (4 no non-zero-weight SNP in the LD ref, 1 > 50% weight SNPs missing in GWAS, 2 imputation r² < 0.7).
- Allele check on a strong mQTL: cg05992904, top SNP rs5768681 (GoDMC Z = −160 for a1 = T, w = −0.029),
  GWAS Z for T = −2.99 → expected positive; GenoDisc z = +3.060, MIMOSA z = +3.060.
- chr22 of the test GWAS: 2,387 CpG models → 528 dropped at prep, 1,852 tested, 7 skipped; no CpG
  Bonferroni- or FDR-significant (top cg07945148 z = 4.18, p = 2.9e-5).
- Default DAG (`run_package_results`, tests/config_test.yaml and config_test_full.yaml) is identical to
  the pre-change HEAD with `mwas_mimosa` F, T or absent (same 65 / 149 jobs, same inputs/outputs/shell).
- Cost: `prep_mimosa_weights` 1 h 27 min, 3.6 GB RSS (one-off per resdir); `run_mwas_mimosa` chr22
  1 min 51 s, 1.1 GB RSS. Converted weights 92,244 files, 409 MB.

## Positive control: high cholesterol (2026-12-04)
GWAS: UK Biobank 20002_1473 self-reported high cholesterol, Neale lab round 1 (the GWAS the
MIMOSA paper names; N = 337,159), compared with the published MIMOSA `HCH.txt` (Zenodo 8400313).
- 91,749 CpGs tested (published 91,555); 224 Bonferroni (p < 5.45e-7), 1,070 FDR < 0.05; published 292.
- 206 Bonferroni CpGs significant in both; 85/86 published-only reach FDR < 0.05 here (81 with p < 1e-4).
- 206/224 Bonferroni CpGs lie within 500 kb of a genome-wide-significant GWAS SNP (4% of random CpGs);
  hits at APOB, CELSR2/SORT1, TRIB1, APOE, ANGPTL3, HMGCR, LDLR, LPA, HNF1A, PCSK9, NPC1L1, ABCG5/8.
- **The published HCH z-scores have the opposite sign** (cor −0.90; 205/206 shared hits opposite).
  The GWAS orientation here is correct (PCSK9 rs11591147-T and APOE rs7412-T lower risk). Re-running
  MIMOSA's own script on chr22 reproduces the published sign only with GWAS Z negated (cor +0.77 vs
  −0.77), so the published run's GWAS allele coding was reversed. Direction-free agreement: cor(|z|) 0.82.
- Published `HCH.txt` lists `cg02151301` twice; the extra row (ElNet, R² 0.235) is consistent with the
  malformed `cg02152968` model output under its neighbour's name.

## Polymethylation score files (`mwas_mimosa_pms`, 2026-12-05)

Analogous to the polytranscriptomic scores (IFRisk pT + clump). Flag `mwas_mimosa_pms: F` (requires
`mwas_mimosa: T`); run with `snakemake mwas_mimosa_pms_all --config mwas_mimosa=T mwas_mimosa_pms=T`.
EUR GWAS only; not in report, bundle, viewer or Django.

Steps:
1. `predict_mimosa_methylation` (once per resdir): FeaturePred V2.0 (`--all_mod T`; its default model choice
   fails on the NA cv p-value) predicts every MIMOSA CpG into the 665 EUR reference individuals
   (`1KG.Phase3.EUR.MAF_001.chr*`, the same full MAF > 1% reference TWAS feature prediction uses, so it
   includes strand-ambiguous SNPs, unlike the MWAS's `.fusion.` ref). `scripts/format_mimosa_pred.R` renames
   columns to CpG IDs and drops CpGs that are constant/missing (337) or not predicted (13; all 13 have no
   weight SNPs in the reference and were also untestable in the MWAS), listed in `*.unpredicted.tsv`.
   91,894 CpGs predicted. 2 h 27 min on 8 cores, 2.6 GB.
2. `build_mimosa_cormat` (once per resdir; `scripts/mwas_cormat.R`): **signed** sparse correlation matrix of
   predicted methylation, per chromosome, keeping pairs that IFRisk would compare (|ΔPOS| < 5 Mb + 2 × 0.5 Mb
   padding) with r² ≥ 0.01. No `abs()` and no `nearPD` (the TWAS `build_cor_matrix.R` does both: CpG
   neighbours are often negatively correlated, ~45% of correlated pairs on chr22, and nearPD densifies and
   shifts entries). Not used by the clumping itself; provided for summary-level score tests. 31 s, 3.3 GB, 29 MB.
3. `mwas_mimosa_pms` (per GWAS; `scripts/run_mwas_pms.R`): IFRisk V1.0 (pinned `bc90d07`) on the MWAS results
   with the predicted reference methylation: clump r² 0.1, `--cor_window 5e6`, pTs 0.5 … 1e-6, MHC reduced
   to its top CpG. Outputs `pms/{gwas}_mwas_mimosa_pms.score.txt.gz` (clumped CpGs: CpG CHR POS MODEL
   MWAS_Z MWAS_P, sorted by P; the score weight is MWAS_Z, select CpGs by MWAS_P ≤ pT) and
   `.NFeat.tsv` (per pT: CpGs, CpGs after clumping). IFRisk's own reference-sample scores are discarded.
   HCH: 10 min, 2.6 GB.

HCH (UKB) NFeat: pT 0.5 52,000 → 48,186 clumped; 0.05 9,785 → 7,331; 1e-3 1,298 → 499; 1e-4 647 → 191;
1e-6 240 → 68.

### Validation (summary-level, independent samples)

Score association in an independent MWAS: Z = Σ wᵢzᵢ / √(wᵀRw), w = discovery MWAS Z of the score CpGs,
z = their MWAS Z in the independent GWAS, R = the signed predicted-methylation correlation matrix; plus a
2,000-draw sign-flip permutation. Discovery HCH (Neale UKB) vs GLGC 2013 total cholesterol (TC; no UKB
samples). GLGC is HapMap-imputed, so its MWAS tested only 11,454 CpGs (78,897 had > 50% of weight SNPs
missing); the HCH score was evaluated on those.

| direction | pT | CpGs used | wᵀRw/wᵀw | Z | sign agreement | cor(Z) |
|---|---|---|---|---|---|---|
| HCH score → GLGC MWAS | 0.5 | 5,977 | 3.9 | 9.4 | 0.56 | 0.21 |
| | 0.05 | 795 | 2.6 | 10.5 | 0.64 | 0.40 |
| | 1e-3 | 44 | 1.15 | 17.6 | 0.75 | 0.78 |
| | 1e-5 | 6 | 1.00 | 21.0 | 1.00 | 0.97 |
| GLGC score → HCH MWAS | 0.5 | 5,433 | 2.6 | 12.4 | 0.56 | 0.22 |
| | 0.05 | 649 | 1.3 | 15.6 | 0.61 | 0.43 |
| | 1e-3 | 49 | 1.02 | 19.7 | 0.80 | 0.80 |
| | 1e-5 | 14 | 1.02 | 20.6 | 0.93 | 0.94 |

Sign-flip permutation p = 5e-4 (the minimum) for all pTs with ≥ 15 CpGs. wᵀRw/wᵀw ≈ 1 at strict pTs
(clumped CpGs nearly independent) but 2.5–3.9 at loose pTs: many weakly correlated (r² < 0.1) pairs remain,
so a score test that ignores R would be inflated. Both traits share the major lipid loci, so this is a
replication of the score's direction and ranking, not of novel biology.

Observed EWAS (Smith et al. 2024, Generation Scotland TC, EPIC, N = 18,270; EWAS Catalog list truncated at
p < 1e-4, 2.2% of MWAS CpGs): clumped score CpGs show no enrichment (OR 1.1–2.7, all P > 0.05) and no sign
agreement. Unclumped HCH Bonferroni CpGs: 18/224 in the list (8%; binomial P = 4e-6), 15/18 same direction
(P = 0.004). Observed EWAS hits for cholesterol mainly reflect lipid-level feedback (SREBF2, DHCR24, SQLE,
LDLR, CPT1A), so modest overlap with genetically predicted methylation is expected.

### Extended validation (`pipeline/misc/mwas_pms_validation/`)

A fuller analysis covers 7 traits: height, BMI, body fat %, WHR, HDL, TC and glucose. It uses UKB
(or Pulit 2019) discovery GWAS and UKB-free replication GWAS (GIANT, GLGC). The scores are compared
against the full GS OSCA EWAS summary statistics (Smith et al. 2024, DataShare). The code and report
(`mwas_pms_validation.Rmd`) are in git; data and outputs are kept outside git
(`/scratch/prj/neurohackpain/GenoDisc/analyses/mwas_pms_validation`).

- **Replication:** the MWAS replicates well across GWAS. cor(Z) among score CpGs is 0.3–0.75 at
  pT 0.5 and 0.7–0.98 at pT ≤ 1e-4; height is the strongest.
- **Agreement with observed GS methylation:** weak. Sign agreement is 50–63%, cor(Z) is 0.02–0.35,
  and the approximate r(PMS, trait) is ≤ 0.045.
- **Target-sample scores:** `scripts/calc_pms.R` computes PMS from observed methylation. Score files
  were shared with Generation Scotland (AMBER collaboration, Dec 2026) for an individual-level test.

## Citation / licence
Melton HJ, Zhang Z, Deng H, Wu L, Wu C (2024). MIMOSA: a resource consisting of
improved methylome imputation models increases power to identify CpG
site–phenotype associations. *Epigenetics*. Models: CC BY 4.0 (Zenodo 8400313);
annotation file from https://github.com/ChongWuLab/MIMOSA (MIT).
