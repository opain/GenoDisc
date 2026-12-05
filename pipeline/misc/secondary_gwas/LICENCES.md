# Licences and permissions of the reference GWAS

Every reference GWAS has `licence`, `conditions`, `permission_status` (`pending` / `confirmed` / `not_required`) and `permission_note` columns in `sumstat_repo.csv`. Update those columns as permissions are confirmed, then publish the catalogue (see `rebuild_secondary_gwas.Rmd`, "Catalogue"). To withdraw a GWAS without deleting its file, set `retired = T`.

Users of GenoDisc never receive the reference summary statistics. They receive only LDSC genetic-correlation estimates between their GWAS and the references.

## Imported set (shared-genetics-28)

Conditions as recorded in the contributor's `01_DATA/config/data_access.tsv` (read 28–30 November 2026).

### PGC — PGC terms

`ADHD_Demontis2023`, `ANX_Strom2026`, `AN_PGCED2026`, `ASD_Grove2019`, `BD_OConnell2025`, `MDD_Adams2025`, `OCD_Strom2025`, `PTSD_Nievergelt2024`, `TS_Yu2019`

Conditions: scientific research only, no redistribution or posting elsewhere, no attempt to identify participants, cite the PGC publications. Ask: is server-side use as an LDSC rG reference in a public web service (users get rG estimates only, never the summary statistics) acceptable?

Status: pending

### IHGC — IHGC approval required

`MIG_Hautakangas2022`

The provider README requires IHGC approval of the project. Ask for approval of use as a GenoDisc reference GWAS. Until then consider retired=T for MIG_Hautakangas2022.

Status: pending

### Synapse — Synapse (no stated conditions)

`SCZ_Bigdeli2026`

SCZ (Bigdeli 2026) is a PGC schizophrenia release hosted on Synapse; no access requirement was attached. Confirm with the PGC SCZ working group, together with the PGC request.

Status: pending

### Complex Trait Genetics lab, Amsterdam — CC BY-NC-SA 4.0

`COG_Savage2018`

CC BY-NC-SA 4.0 (lab page; Zenodo says CC BY-SA 4.0). Non-commercial use with attribution: compatible if GenoDisc is non-commercial; cite Savage 2018.

Status: pending

### DIAGRAM consortium — DIAGRAM terms

`T2D_Mahajan2018`

Terms accepted at download: no attempt to identify participants, not to be posted on another website, cite Mahajan 2018. Server-side use should be fine; confirm.

Status: pending

### CC BY 4.0

`MS_Zeng2026`

CC BY 4.0 (Zenodo): attribution only; cite the paper.

Status: pending

### CC0 1.0

`ALS_vanRheenen2021`, `ALZ_EADB2026`, `CAD_Aragam2022`, `CRT_SA_Smeland2025`, `CRT_TH_Smeland2025`, `Stroke_Mishra2022`

GWAS Catalog deposits under CC0 1.0: no permission needed; cite the paper.

Status: pending

### EMBL-EBI terms

`ET_Verma2024`, `LBD_Chia2021`, `PD_Nalls2019`

GWAS Catalog deposits under EMBL-EBI terms of use, no further owner conditions found. PD: the public release excludes 23andMe (the full set needs a 23andMe application, not used). ET: the paper names dbGaP for MVP summary statistics; check whether the GWAS Catalog copy carries any MVP condition.

Status: pending

### None stated

`CKD_Wuttke2019`, `FE_ILAE2023`, `GGE_ILAE2023`, `Height_Yengo2022`, `IBD_deLange2017`

No licence or conditions stated by the consortium (CKDGen, ILAE, GIANT, IIBDGC). Cite the papers; GIANT asks users to cite Yengo 2022, CKDGen asks publications to link the CHARGE dbGaP results. Consider a courtesy email.

Status: pending

## Rebuild panel (49 GWAS from the original database)

Licences have not been documented yet (`permission_status = pending`). Check each against its source, in particular any release that includes 23andMe data and any PGC release.

`ADHD06`, `ALCD07`, `ALCU02`, `ALSD01`, `ALZH01`, `ANOR02`, `ANXI07`, `ASTH02`, `ATOP01`, `BFPC04`, `BIPO04`, `BODY11`, `BODY14`, `CANU03`, `CHRO01`, `CHRO02`, `CRPR01`, `DEPR02`, `DIAB05`, `EDUC03`, `GLYC19`, `GLYC22`, `HIPP01`, `IBOS01`, `INCO01`, `INCO03`, `INSO03`, `INTE03`, `LONE01`, `LONG03`, `LUPU01`, `MENA02F`, `MENO01F`, `MIGR02`, `NEUR05`, `OBES01`, `OCDI02`, `PAIN01`, `PHYS01`, `REAC01`, `REPR01`, `REPR02`, `RISK01`, `SCHI04`, `SEXH09`, `SMOK11`, `SUBJ01`, `ULCC01`, `URIN07`
