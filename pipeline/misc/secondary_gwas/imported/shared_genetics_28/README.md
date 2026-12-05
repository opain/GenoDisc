# Imported reference GWAS: shared genetics of 28 traits

These 28 reference GWAS were prepared by Chloe (PhD student in the group) for her
study of shared genetic architecture across 28 psychiatric, neurological and
related traits. Her study repository (`/scratch/prj/neurohackpain/shared-genetics-28`)
holds the code, parameters and run records of that preparation. GenoDisc imported
her final LDSC-munged files (step 03, `attempt_03`, 2 December 2026) without
re-running her QC.

`manifest.tsv` lists, for each trait, the GenoDisc code, catalogue fields,
citation, source release, provider, genome build, N definition and the provider's
conditions of use, as recorded in her `01_DATA/config/traits_28.tsv` and
`01_DATA/results/data_sources_28.tsv`. `import_report.tsv` is the output of the last
import.

## How the source files were prepared (Chloe's pipeline)

- **Sources:** published GWAS summary statistics of European or mostly European
  ancestry. The raw file of each release is pinned by SHA256.
- **Variant QC (her step 02):**
  - autosomes 1-22 only;
  - two different single-base alleles that are not strand-ambiguous;
  - a match to the reference by rsID or by position and alleles, allowing swapped or strand-flipped alleles;
  - a valid P and a finite, non-zero Z;
  - N > 0, and frequency and INFO in range where the release has them;
  - SNPs matched by more than one row are removed.
- **Effect alleles:** set from the provider's documentation and checked against 55
  anchor variants of known direction (53 agree, 0 opposite, 2 absent from the reference).
- **Sample size:** effective N for binary traits. The recipe depends on the release:
  - the provider's effective N;
  - twice the provider's half effective N;
  - or 4·cases·controls/(cases+controls), from per-SNP or study counts. This is an
    approximation for IBD, LBD, Stroke, ASD, TS, CAD, ADHD, PD, ET and CKD.

  A SNP is kept when its N is at least the 90th percentile of N divided by 1.5.
- **Munging (her step 03):** LDSC 1.0.1 (commit `2fdeeb3`) `munge_sumstats.py`
  `--merge-alleles w_hm3.snplist --info-min 0.9 --maf-min 0.01`, signed Z, with
  the N column above.

## What the import changes (`../../import_premunged.R`)

1. It drops SNPs with a missing Z: munge lists every w_hm3 SNP.
2. It adds CHR and BP (GRCh37) from the 1000 Genomes reference that the rebuild
   panel uses (`data/1kg/1KG.Phase3.MAF_001.chr*.rds`). SNPs with no position in
   that reference are dropped; there are 0 to 10,557 per trait, under 1% in every case.
3. It writes the house format `CHR SNP BP A1 A2 Z N` and validates it the same
   way as the rebuild panel.

Alleles, Z and N are unchanged. Munge logs and `COMPLETED.json` of each trait are
kept beside the data in `secondary_gwas/provenance/<code>/`, not in this repository.

## Replaced references

These now have `retired = T` in the catalogue. They are hidden from the
submission picker, but their files are kept for old jobs.

| Retired | Replaced by |
|---|---|
| ADHD06 | ADHD_Demontis2023 |
| ALSD01 | ALS_vanRheenen2021 |
| ALZH01 | ALZ_EADB2026 |
| ANOR02 | AN_PGCED2026 |
| ANXI07 | ANX_Strom2026 |
| SCHI04 | SCZ_Bigdeli2026 |
| DIAB05 | T2D_Mahajan2018 |
| INTE03 | COG_Savage2018 |

`MIG_Hautakangas2022` itself was withdrawn (`retired = T`) after the licence audit: IHGC releases these
summary statistics only for an approved project. See `../../LICENCES.md`.

These are kept beside the new imports:
- MIGR02 and OCDI02 are different releases of the same traits.
- BIPO04, DEPR02, URIN07 and ULCC01 are related but different phenotypes.

## Re-running

```sh
Rscript import_premunged.R imported/shared_genetics_28/manifest.tsv \
    /scratch/prj/neurohackpain/GenoDisc/pipeline_resources/data/secondary_gwas/chloe [--dry-run]
```

A re-import overwrites the files and catalogue rows of these codes, but keeps any
`permission_status`/`permission_note` already recorded.
