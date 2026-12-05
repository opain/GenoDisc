# MIMOSA MWAS polymethylation-score validation (internal)

How well do polymethylation scores (PMS) built from MIMOSA MWAS results
(`mwas_mimosa_pms`, see `docs/methods/mwas_mimosa.md`) carry over to

1. an **independent MWAS** of the same trait (genetically predicted methylation), and
2. an **observed-methylation EWAS** — the Generation Scotland (GS) EWAS of six metabolic
   traits (Smith et al. 2024, AJHG; full OSCA summary statistics, Edinburgh DataShare,
   CC BY 4.0). GS is the intended target sample for the PMS.

Results and interpretation: `mwas_pms_validation.Rmd`.

## Layout

| file | |
|---|---|
| `gwas.tsv` | GWAS used: name, downloaded file, formatter type, label |
| `comparisons.tsv` | discovery score → validation (MWAS or GS EWAS file) |
| `scripts/download.sh` | SLURM: downloads into `raw/` (sources + MD5SUMS) |
| `run.sh` | SLURM driver: format GWAS + EWAS, run GenoDisc `mwas_mimosa_pms_all`, then `validate.R` (each step skipped if its output exists) |
| `scripts/format_gwas.R` | Neale UKB r2 / GLGC 2013 / GIANT 2014/2015 / Pulit 2019 → GenoDisc columns |
| `scripts/format_gs_ewas.R` | GS OSCA EWAS → CpG CHR POS Z P N (basic and 20-methylation-PC models) |
| `scripts/validate.R` | comparison statistics → `results/*.tsv` |
| `scripts/calc_pms.R` | computes PMS in a target sample from observed methylation and a score file (standalone, for collaborators) |
| `mwas_pms_validation.Rmd` | report, reads `results/*.tsv` |

## Data (not in git)

Everything is written to `MPV_DATA` (default
`/scratch/prj/neurohackpain/GenoDisc/analyses/mwas_pms_validation`):
`raw/` downloads (+ `MD5SUMS`), `gwas/`, `ewas/`, `out/` (GenoDisc outdir), `results/`, `logs/`.
Download sources are listed in the Rmd.

## Run

```bash
sbatch --output=$MPV_DATA/logs/run_%j.out run.sh
Rscript -e 'rmarkdown::render("mwas_pms_validation.Rmd", params = list(data = Sys.getenv("MPV_DATA")))'
```

To add a trait: download its GWAS into `raw/`, add a row to `gwas.tsv` (and a formatter type
if needed), add rows to `comparisons.tsv`, re-run `run.sh`.
