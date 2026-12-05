# Licences and permissions of the reference GWAS

GenoDisc stores each reference GWAS on the server (HapMap3 SNPs; `SNP A1 A2 Z N`)
and uses it only to estimate LDSC genetic correlations with a user's GWAS. Users
receive rG estimates and the citation, never the reference summary statistics.
Each provider's terms were checked against that use.

## Where this is recorded

- `licence_audit.tsv` holds the full audit: one row per code, with the access route, licence, conditions, required
  acknowledgement, whether the file includes 23andMe data, the URL the terms were read from, a verdict, the action,
  a quoted piece of evidence, and the confidence. The first audit was on 2026-12-05.
- `sumstat_repo.csv` holds the same fields per code: `licence`, `conditions`, `access`, `includes_23andme`,
  `acknowledgement`, `terms_url`, `audit_verdict`, `audit_date`, `permission_status` and `permission_note`.
  `permission_note` holds the action.
  - `permission_status` is `not_required` for an open licence that asks only for attribution (`ok`). Otherwise it
    is `pending` until the provider answers. Then set `confirmed`, or set `retired = T` if they refuse.
  - A re-import (`import_premunged.R`) keeps these fields once they are recorded.
- `licence` in the catalogue is a short display label, linked on the web page to `terms_url`. The full wording is in
  `conditions` and in `licence_audit.tsv`.
- After editing, publish the catalogue (`rebuild_secondary_gwas.Rmd`, "Catalogue") and restart the Django workers.

Verdicts: `ok` means an open licence that asks only for attribution. `likely_ok` means the terms don't forbid
server-side derived use; a courtesy confirmation is optional. `ask` means the terms restrict use or redistribution,
so confirm with the provider. `problem` means the terms (or the way we obtained the file) don't cover a public
service.

| Verdict | Codes |
|---|---|
| ok | 18 → 20 after re-sourcing (incl. the new `TT_F_Ruth2020`) |
| likely_ok | 47 → 48 |
| ask | 7 |
| problem | 5 → 2 |

## 1. Problems: withdrawn

All five were set to `retired = T` on 2026-12-05, with no `replaced_by`. Two remain withdrawn (below); `SEXH09` was replaced. The web app's Reference GWAS page shows
them as "Withdrawn". Their files are kept so old jobs can still be re-run. Reinstate a code by clearing `retired`
once the action below is done.

| Code | Issue | Options |
|---|---|---|
| `MIG_Hautakangas2022` | The full IHGC 2022 summary statistics (excl. 23andMe) are released only after approval of a secondary-analysis proposal ("not freely available for commercial or for-profit purposes"). The approval for the student's project does not cover GenoDisc. | Submit an IHGC proposal for GenoDisc reference use (IHGC chair, Prof Dale Nyholt). Retire until approved. `MIGR02` remains as an open (CC0) migraine reference. |
| `PHYS01` | Obtained by personal communication (Hanscombe 2018); there is no public release or paper. | Ask Ken Hanscombe / Cathryn Lewis (KCL) for written permission and a citation, or retire. |

**Resolved on 2026-12-05.** `LUPU01` and `GLYC19` were rebuilt from public releases and reinstated; `SEXH09` was
replaced by a new code built from a public release. All are listed in `public_sources.csv`; see
`rebuild_secondary_gwas.Rmd`, "Public sources".

| Code | Was | Now |
|---|---|---|
| `LUPU01` | ImmunoBase copy under a Data Access Agreement | GWAS Catalog GCST003156 (EMBL-EBI terms). Z is identical to the old copy at every SNP. N stays 7,219 cases / 15,991 controls (the paper's GWAS; the Catalog's 5,201 / 9,066 is its curation note). |
| `SEXH09` | Ruth 2016 testosterone: TwinsUK only, N ≈ 2,657, no public release; probably shared by the authors | Retired, `replaced_by = TT_F_Ruth2020`: Ruth 2020 total testosterone in women, UK Biobank, N 230,454, GWAS Catalog GCST90012112 (EMBL-EBI terms). SEXH09 was in women, so the female GWAS is the like-for-like replacement. LDSC h² 0.154 (0.015); rG with SEXH09 0.71 (0.25). |
| `GLYC19` | Personal-communication copy | MAGIC public release `FG_combined_1000G_density_formatted_21-03-29.txt.gz`, with the MAGIC acknowledgement. SNPs below LDSC's N floor (P90 / 1.5 among HapMap3 SNPs) were dropped. rG with the old copy is 1.000 (SE 0.002). |

## 2. Permission requests to send (`ask`)

Draft emails for sections 1–3 are kept with the data, not in this repository:
`pipeline_resources/data/secondary_gwas/licence_correspondence/drafts_2026-12-05.md`. Keep replies in the same folder.

- **SSGAC: `EDUC03`, `SUBJ01`, `DEPR02`, `RISK01`.**
  - The portal terms (thessgac.com/register, click-through) say "I will not republish or share this data with
    anyone else, including co-authors". They also require secure storage, citation, and a copy of any publication.
  - The terms invite requests for exceptions. Send one email to contact@ssgac.org describing the server-side,
    rG-only use.
  - Mention `REPR01`/`REPR02` (Barban 2016, co-led by SSGAC) in the same email as a courtesy.
- **ENIGMA: `HIPP01`.** Downloads now go through an application that ENIGMA vets. The old click-through banned
  secondary distribution and allowed non-commercial use only. Email enigma@ini.usc.edu.
- **`LONE01`** (Gao 2017, loneliness): the file has been withdrawn from the PGC download page, so its terms can't be
  verified. Ask PGC or the corresponding author, or retire it (its N is only 7,556).
- **`CRPR01`** (Ligthart 2018, CRP): no provider page or terms were found, and the GWAS Catalog has no full
  summary statistics. Find where our file came from. If it was OpenGWAS `ieu-b-35` (open), record that; otherwise
  ask the CHARGE Inflammation working group.

## 3. Courtesy confirmations (`likely_ok`)

These terms don't forbid our use, but a short email is good practice.

- **PGC:** one email to the PGC summary-statistics contact (Grace Lutter, graced@email.unc.edu) covering every
  active PGC-hosted code.
  - The codes: `ADHD_Demontis2023`, `AN_PGCED2026`, `ANX_Strom2026`, `ASD_Grove2019`, `BD_OConnell2025`,
    `MDD_Adams2025`, `OCD_Strom2025`, `PTSD_Nievergelt2024`, `TS_Yu2019`, `BIPO04`, `OCDI02`, `CANU03`, `ALCU02`.
  - The terms (pgc.unc.edu, click-through) say: "Investigators will not cross-post these data or make them
    available elsewhere … will only use these data for scientific research" (commercial use needs Data Access
    Committee permission). They also forbid re-identification and require citing the PGC papers.
- **`SCZ_Bigdeli2026`:** this is not a PGC release. It is in the authors' Synapse project (syn60527562), includes
  Million Veteran Program data, and carries no stated terms. Send a courtesy note to Tim Bigdeli / Panos Roussos.
- **Project MinE (`ALSD01`, retired):** info@projectmine.com.
- **DIAGRAM (`T2D_Mahajan2018`):** the terms forbid reposting the data on a third-party website, which we don't
  do. Optionally contact Anubha Mahajan.
- **MVP (`ET_Verma2024`):** the GWAS Catalog copy is under EMBL-EBI terms, but MVP's other route is controlled
  (dbGaP). Optionally confirm with the authors.
- **Optional:** CTG Amsterdam (`COG_Savage2018`, `INTE03`, `INSO03`; CC BY-NC-SA 4.0, compatible with
  non-commercial use), GIANT, CKDGen, IIBDGC.
- **`BFPC04`** (own production from UK Biobank): confirm which UK Biobank application it was made under and that
  the service use is covered.

## 4. Required acknowledgements

The catalogue's `acknowledgement` column holds the wording to display. The web app's Reference GWAS page lists it
for every active reference that has one, and asks users to include it with the citation. The wording below is the
provider's; for EAGLE and TSAICG it is our phrasing of what they ask.
- `BFPC04`: add the UK Biobank application number to its wording once confirmed.
- Retired codes keep their wording in the catalogue but are not listed on the page.

| Codes | Wording |
|---|---|
| `GLYC19`, `GLYC22` (MAGIC) | "Data on glycaemic traits have been contributed by MAGIC investigators and have been downloaded from www.magicinvestigators.org", plus the paper citation |
| `ALSD01` (Project MinE) | "The authors would like to thank the Project MinE GWAS Consortium." |
| `ALZH01` (IGAP) | The IGAP acknowledgement and its funding text (see `licence_audit.tsv`) |
| `ATOP01` (EAGLE) | Acknowledge the EAGLE eczema consortium and cite Paternoster 2015 (Non-Commercial Government Licence v2); keep the provider README with the file |
| `TS_Yu2019` (TSAICG) | The listed funding sources (see `licence_audit.tsv`) |
| `BFPC04` (UK Biobank) | "This research has been conducted using the UK Biobank Resource under Application Number …" |

## 5. Data and metadata issues found by the audit

**Fixed (2026-12-05):**
- `MENA02F` was built with N = 329,345, which includes 23andMe, but the release excludes 23andMe. It was rebuilt
  from the public ReproGen file with N = 252,514 (ReproGen 179,117 + UK Biobank 73,397; Day 2017). Z is unchanged,
  and the LDSC h² estimate rises from 0.16 to 0.21.
- `MIGR02` was catalogued as Hautakangas 2026 (N 967,534). The file (GCST90671940, CC0, N = 341,050 in the file)
  is the UK Biobank-only migraine GWAS from Hautakangas 2022 (10,881 cases / 330,169 controls). Its citation, N and
  label were corrected.
- `AN_PGCED2026` now cites Termorshuizen et al. 2026, Nat Ment Health (PMID 42718672).
- `SCZ_Bigdeli2026` was relabelled "Schizophrenia (Bigdeli 2026)"; it is not a PGC release.

**Still to do:**
- `BIPO04`: the stored file name (`daner_pgc3_BDI_nm.neff`) is not the public `pgc-bip2021-BDI.vcf.tsv.gz`.
  Confirm it was derived from the public file.
- `PD_Nalls2019` and `PAIN01`: confirm the files match GCST009325 and GCST90129461 respectively.
- `ANOR02`: whether it includes 23andMe is unclear (it is retired).
- Wrong DOIs in the original database: `ALCU02` (should end 18040369) and `NEUR05` (points to the preprint).
- Outdated download links (old MAGIC FTP, GRASP, fox.nhlbi, old GIANT/PGC pages): current URLs are in
  `terms_url`.

## Re-auditing

Recheck a code's terms when it is re-sourced or a provider changes its page. Add a new row with a later
`audit_date` to `licence_audit.tsv`, then update the catalogue fields from it.
