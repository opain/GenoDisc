# Contributing to GenoDisc

This guide shows how to add a new optional **analysis ("method")** or **reference dataset** to the
GenoDisc Snakemake pipeline. GCTB **SBayesRC** (SNP-h² + polygenicity) is the worked example; its
completed contribution package is `pipeline/docs/methods/sbayesrc.md`.

A contributor implements the analysis/dataset in the pipeline and fills in a structured
**contribution form** (`pipeline/docs/method_contribution_template.md` or
`dataset_contribution_template.md`). A maintainer then integrates it into the GenoDisc website
(the job-submission panel) and the user documentation — **contributors don't need to do that part**
(see "Maintainer integration" at the end).

AI assistants: see [`AGENTS.md`](AGENTS.md) for the condensed checklist.

## Layout
- `pipeline/Snakefile` — includes the per-topic rule files.
- `pipeline/rules/*.smk` — rules. `dependencies.smk` stages software/reference data into `resdir`;
  `sumstat_qc.smk` defines the GWAS-list DataFrames; `report.smk` assembles the `package_results`
  target.
- `pipeline/scripts/*.R` — worker scripts (one per rule), plus
  `scripts/functions/{utils_functions.R,package_results_functions.R}` and `scripts/reader.R`.
- `pipeline/config.yaml` — the base config (every flag defaults here; user/test configs extend it).
- `pipeline/shiny_apps/output_explorer_embed/` — the results viewer (reads the packaged bundle).

## Adding an analysis — conventions (learned from clump/cojo/finemap)
1. **Config flag.** Add `<name>: F` to `config.yaml` with a comment. Read it in rules via
   `config["<name>"] == "T"` and in R via `read_param(config, '<name>', return_obj = F) == "T"`.
2. **Per-population reference.** `sumstat_qc.smk` builds `gwas_list_df` / `gwas_list_df_eur`. Pick the
   reference by the GWAS `population` column via a `params` lambda interpolated into the shell path
   (copy `rule clump`/`rule cojo`). Subset the GWAS list to the populations the method supports (e.g.
   `gwas_list_df_sbrc` = EUR/EAS/AFR) and iterate that subset in `report.smk`.
3. **Reference staging.** Add a `download_*`/`install_*` rule in `dependencies.smk` (see "Adding a
   reference dataset" below). Append its output to `resource_inputs` under `if config["<name>"]=="T":`.
4. **Rule + worker script.** New `rules/<name>.smk`, `include`d in `Snakefile`; invokes
   `scripts/<name>.R --pipeline_dir {workflow.basedir} --gwas {wildcards.gwas} --config_file
   {params.config_file} ...` with `conda:`, `benchmark:`, `log:`, realistic `resources:` (declare
   `threads` from a config key when the tool is multi-threaded). The worker sources
   `scripts/functions/utils_functions.R` for `read_param`.
5. **Report target.** In `report.smk`, under `if config["<name>"] == "T":`, append the final per-GWAS
   output to `myoutput` (iterate the right GWAS subset).
6. **Packaging.** Add `process_<name>(config, gwas)` to `package_results_functions.R` (gated on the
   flag, returns `NULL` when absent) and call it in `package_results.R`. Nesting under an existing
   block (e.g. `gwas_qc$<name>_dat`) needs **no** `.gd_block_ids` change in `scripts/reader.R`; a new
   top-level block does.
7. **Viewer (optional).** Add the flag to `parse_config_flags()` in
   `shiny_apps/output_explorer_embed/R/utils_config.R`, widen the relevant `toggle(...)` gate in
   `app.R`, and render from the packaged block in the appropriate `R/mod_*.R` module.
8. **Tests.** Add a dedicated test config (e.g. `tests/config_<name>.yaml`) and enable the flag in
   `prepare_resources.yaml`.

Don't rely on training data for external-tool versions/flags — check the official docs and confirm
against the real binary (e.g. GCTB's `.parRes`/MCMC output differs from older docs).

## Adding a reference dataset
Reference data is staged into the pipeline's resource directory (`resdir`) by a download rule, so a
run is self-contained. Follow the pattern used by `download_ldsc_scores`/`download_ldsc_hm3`,
`download_eqtlgen`, and `download_biomart` in `rules/dependencies.smk`:
1. **Download/prep rule** `download_<name>`: `params: resdir=resdir`, `conda: "../envs/main.yaml"`,
   `benchmark:`/`log:`. Shell either `wget -O {params.resdir}/data/<name>/<file> <official URL>` then
   `unzip`/`tar -xf`/`gzip -d` and `rm` the archive, or `Rscript .../scripts/<name>.R --resdir
   {params.resdir}`. Prefer a stable **official** URL over mirrors/drives.
2. **Output under `{resdir}/data/<name>/…`** — a concrete sentinel file (e.g. `.../ldm.info`), or
   `touch(f"{resdir}/data/<name>.done")` when the payload is many files.
3. **`resource_inputs` entry** appended in the matching gated block (or the always-on core `extend`).
   `rule prepare_resources` consumes `resource_inputs`, so this is what makes it stage.
4. **Config key** (optional): a T/F feature toggle, or an explicit path key with an `NA` fallback to
   the staged copy in `resdir`.
5. **Encode version/build/ancestry** in the filename/subdir (e.g. `grch37`, `<POP>/`), the convention
   used throughout `dependencies.smk`.

Fill in `pipeline/docs/dataset_contribution_template.md` (source/URL, version, build, ancestry,
licence/redistribution terms, citation, download rule, config key, size).

## Fill in the contribution form
Copy `pipeline/docs/method_contribution_template.md` (or `dataset_contribution_template.md`) to
`pipeline/docs/methods/<flag>.md` and complete every field — including licence, citation, maintainer
contact, and known failure modes. The viewer-presentation prose and the technical write-up are
drop-in text the maintainer pastes into the docs. `pipeline/docs/methods/sbayesrc.md` is a completed
example. (`pipeline/docs/*` is intentionally separate from the repo-root `docs/` RMarkdown site.)

## Worked example — GCTB SBayesRC
See `pipeline/docs/methods/sbayesrc.md` for the full specifics. In brief: official **gctb 2.5.5**
binary (`rule download_gctb`); eigen-LD + annotation references downloaded from the official GCTB
site by `rule download_sbayesrc_ref`/`download_sbayesrc_annot`; the worker (`scripts/sbayesrc.R`)
builds a COJO `.ma`, runs `gctb --impute-summary` then `gctb --sbayes RC --out-freq 1`, parses the
post-burn-in `hsq` MCMC trace (posterior mode + 95% HPD + mean/SD) and `.parRes` (polygenicity),
writes `{gwas}.GW.sbayesrc.clean.csv` (+ `h2_samples.txt`), packaged at `gwas_qc$sbayesrc_dat`.
SBayesRC is genome-wide — the chr22 test config is a mechanics smoke test (h²≈0); use a whole-genome
GWAS for meaningful estimates.

## Adding a QTL panel (TWAS / PWAS / SMR)
Molecular-QTL panels are driven by a single machine-readable **panel registry**:
`pipeline/panels/registry.yaml`, one entry per panel. Nothing panel-specific is hard-coded elsewhere —
the pipeline derives its panel lists from the registry, and the registry is exported into each results
bundle's manifest so the website and viewer read the same metadata. A FUSION-format panel (the only
adapter implemented today) needs **a registry entry, nothing else**; the framework downloads, checks
the checksum, formats, splits and QCs it. The AFR rTWAS panels (`CMC.BRAIN.HERV.AFR`,
`CMC.BRAIN.RNASEQ.AFR`) are the worked example.

**1. The registry schema** (validated strictly at Snakemake parse time by `scripts/panel_registry.py`
— an unknown field, a missing required field, or a value outside the controlled vocabulary is a hard
error, no silent defaults). Required: `id`, `display_name`, `analysis` (list of `TWAS`/`PWAS`/`SMR`),
`qtl_type` (`eQTL`/`pQTL`/`sQTL`/`other`), `feature_type` (`gene`/`HERV`/`protein`/`splice`), `tissue`,
`ancestry` (a GenoDisc pop code `EUR`/`AFR`/`AMR`/`CSA`/`EAS`/`MID`, or `multi:<codes>`),
`training_population`, `sample_size`, `genome_build` (`GRCh37`/`GRCh38`), `id_type`
(`ensembl_gene`/`hgnc_symbol`/`HERV_family_cytoband`/`uniprot`), `source` (`url`, optional
`md5`/`doi`/`archive_member`), `citation`, `licence`, `panel_version`, `date_added`. Optional:
`platform`, `ld_density` (`dense`/`hm3` — **required** for TWAS/PWAS), `fdr_group`,
`gene_based_downstream` (bool), `split`, `ingest`, `sample_size_by_analysis` (`{SMR: 1387}`: a
different N for some of the entry's analyses when they use different datasets, e.g. PsychENCODE's
TWAS weights vs its SMR eQTL data). `sample_size` is the N shown everywhere (results bundle, docs
website, web-app panel picker), so it must be the N of the data the pipeline actually downloads.

**2. To add a framework-ingested FUSION panel**, give the entry an `ingest` block and a `source`:
```yaml
- id: MY.PANEL
  ...
  ld_density: dense              # see (4)
  gene_based_downstream: true    # false for HERV/splice (excluded from TWAS-GSEA/DrugTargetor + gene FDR)
  source: {url: "https://…/weights.tar.gz", md5: "<md5>", doi: "…"}
  ingest: {adapter: fusion, config_flag: twas_panel_my_panel}
```
Then add `twas_panel_my_panel: F` to `config.yaml`. That's it: `rules/panel_ingest.smk` runs one
generic rule (download → `md5sum -c` → extract → `scripts/adapters/fusion_adapter.R` →
`scripts/panel_qc.R`) producing `{resdir}/data/fusion_snp_weights/<id>/<id>.pos` + `<id>.qc.json`.
`dependencies.smk`, `combine_twas.R` and `read_fusion_exp` all pick the panel up from the registry
by its `config_flag` — no edits there.

**3. Splitting one source into several panels** is declarative — add a `split` filter rather than
custom code. One figshare archive holding HERVs **and** genes becomes two independently selectable
panels with two entries sharing a `source`, each with `split: {from: <key>, filter: {feature_type: HERV|gene}}`.
The `fusion` adapter keeps HERV features (`FAMILY_cytoband` ids) for `feature_type: HERV` and the
complement for `gene`.

**4. LD reference (`ld_density`).** `hm3` uses the small HapMap3-restricted reference (result-identical,
far faster) — correct when the weights only span HapMap3 SNPs (GTEx, Broad, fetal-brain panels). `dense`
uses the full `.fusion.` reference — **required** when the weights were trained on a full reference
(PsychENCODE, the HERV/rTWAS panels), else ~80% of weight SNPs are dropped. The ingestion QC report
(`<id>.qc.json`) measures SNP overlap against the ancestry-matched reference — check it before deciding
(the AFR panels retain ~99% on `dense`, ~17% on `hm3`). The LD reference is always ancestry-matched to
the **GWAS** population automatically; `ld_density` only picks dense-vs-HapMap3.

**5. Ancestry is first-class.** Set `ancestry` to the panel's training population. At run time the
pipeline writes `panel_ancestry` + `ancestry_match` onto every result row (one function,
`scripts/functions/ancestry_match.R`): a panel whose ancestry ≠ the GWAS population is **cross-ancestry**
— its COLOC/HEIDI are suppressed and it can never be high-confidence; a matched panel is eligible under
the normal criteria. You don't write any of this; just set `ancestry` correctly.

**6. Format adapters are the extension point.** Two are implemented: `fusion` (pre-built FUSION
weights, above) and `qtl_sumstats_besd` (QTL summary statistics → SMR BESD, below). A new source format
(e.g. PredictDB→FUSION) is a new script under `scripts/adapters/` driven by the registry entry, plus an
`adapter:` value in the registry vocabulary. Don't add a bespoke per-dataset script.

**6a. SMR panels from QTL summary statistics (`adapter: qtl_sumstats_besd`).** For a cis-QTL release
published as full summary statistics (every tested SNP–gene pair), give the entry `analysis: [SMR]` and
an `ingest.qtl` block. Every dataset-specific choice is a registry field; the adapter has no
per-dataset code:

| `ingest.qtl` field | Meaning |
|---|---|
| `files` | List of `{url, md5}`. A `{chr}` in a url expands to chromosomes 1–22; such per-chromosome files take their md5s from `md5_manifest`. Files may hold any chromosomes in any order: they are split by `columns.chr`. |
| `md5_manifest` | Optional `{url, md5}`: an `md5sum`-style list (keyed by file name) for files without a pinned md5. Its own md5 is pinned. |
| `columns` | Source column names. Required: `chr`, `pos`, `effect_allele`, `probe`, `beta`, `se`, `p`. Exactly one of `other_allele` or `alleles` (+ `alleles_sep`, both alleles in one column). Optional: `eaf`, `maf` (folded), `sample_size` (per-row N). A `chr` prefix is stripped; non-autosomal rows are dropped. |
| `freq` | Effect-allele frequency written to the BESD: `column` (the dataset's `eaf`), `reference` (the 1KG+HGDP frequency for the panel's `ancestry`), `maf_oriented_by_ref` (the folded `maf`, assigned to the allele its reference frequency is closer to), or `none`. A frequency of exactly 0/1 is written as NA (SMR rejects it). |
| `n_filter` | Optional `{min_fraction_of_max: x}`: drop SNP–gene pairs whose `columns.sample_size` is < x × the entry's `sample_size` (set `sample_size` to the full meta-analysis N). For meta-analyses where some SNPs were not tested in every cohort. |
| `id_mapping` | `pos_alleles`: match (chr, position in `genome_build`, alleles in either orientation) to the reference and use its rsID, the ID the LD reference and GWAS use. No liftover is needed; both builds are in the reference. Unmatched variants (absent from the LD reference, so unusable by SMR), strand-ambiguous SNPs, indels, strand-flip-only matches and duplicated rsIDs are dropped and counted. |
| `probe_annotation` | `{source: gencode, version: <N>, gtf_md5: <md5 of gencode.v<N>.annotation.gtf.gz>}`. Use the GENCODE release the dataset was quantified with. Gives the `.epi` chromosome, TSS (start on +, end on −), symbol and strand, matched on the version-less Ensembl id. |
| `egenes` | `{url, md5, gene_col, q_col}`: the dataset's gene-level (top-effect) table, used only for the QC eGene count (q < 0.05). |

All tested genes are included; SMR itself tests only probes with a cis-QTL at p < 5e-8. The framework
(`rules/panel_ingest.smk`) downloads and checksums the files (`scripts/adapters/qtl_fetch.py`), builds
one BESD per chromosome (`scripts/adapters/qtl_sumstats_besd.R` → `smr --qfile --make-besd`) into
`{resdir}/data/smr_panels/<id>/`, and writes `<id>.qc.json` (`scripts/panel_qc_smr.R`). The QC report
covers: probes, eGenes, variants and % in the ancestry-matched LD reference, % of eGene top SNPs in the
reference, allele orientation, frequency discordance, and N-filter removals. **Raw downloads and
intermediates are deleted once used; only the BESD stays in `resdir`.** Respect the data terms: never
commit or mirror source QTL data. `rules/smr.smk` (`run_registry_smr`) runs the panel against the
GWAS-population LD reference, relaxing SMR's frequency abort (`--diff-freq-prop 1`) for a non-EUR GWAS or
an ancestry-mismatched panel. `read_smr_exp` packages it under `display_name`. Add the `config_flag` to
`config.yaml` (default `F`).

Worked example: the SABR whole-blood panel (AFR; fastQTL nominal output, folded MAF only):
```yaml
- id: sabr_blood_afr
  display_name: Whole Blood (SABR, AFR)
  analysis: [SMR]
  qtl_type: eQTL
  feature_type: gene
  tissue: Whole blood
  ancestry: AFR
  sample_size: 614
  genome_build: GRCh38
  id_type: ensembl_gene
  fdr_group: smr_gene
  ingest:
    adapter: qtl_sumstats_besd
    config_flag: smr_panel_sabr_blood_afr
    qtl:
      files:
      - {url: "https://zenodo.org/records/15334125/files/SABR_eQTL_allpairs.txt.bgz?download=1",
         md5: ed2934aacd66a65b4dc41b26d16ba396}
      columns: {chr: "#locus_contig", pos: locus_position, effect_allele: allele_alt,
                other_allele: allele_ref, probe: gene_id, beta: slope, se: slope_se,
                p: pval_nominal, maf: maf}
      freq: reference            # source has folded MAF only
      id_mapping: pos_alleles
      probe_annotation: {source: gencode, version: 34, gtf_md5: 53901912df1002aae5a173cb505399d7}
      egenes: {url: "https://zenodo.org/records/15334125/files/SABR_eQTL_genes.txt.gz?download=1",
               md5: 8d75c93fa3f916ee72073260d0a919e7, gene_col: gene_id, q_col: qval}
  source: {url: "https://zenodo.org/records/15334125", doi: 10.5281/zenodo.15334125}
  ...                            # training_population, citation, licence, panel_version, date_added
```
A meta-analysed source with per-chromosome files, its own EAF and per-SNP N (see `metabrain_cortex_afr`
in `panels/registry.yaml`; `metabrain_cortex_eas` is the same without the N filter) uses instead e.g.
`files: [{url: "https://…/release-cortex-AFR-chr{chr}.txt.gz"}]`, `md5_manifest: {url: …, md5: …}`,
`columns: {…, alleles: SNPAlleles, alleles_sep: "/", eaf: SNPEffectAlleleFreq, sample_size: MetaPN}`,
`freq: column` and `n_filter: {min_fraction_of_max: 0.5}`. Never use a bare key `n` (or `y`/`yes`/`no`/
`on`/`off`): the R YAML reader turns it into a boolean.

**7. Tests.** `python3 tests/test_panel_registry.py` (schema validation). Then a chr22 run with your
panel selected, e.g. `snakemake <bundle target> --configfile tests/config_test.yaml --use-conda -c1`,
and confirm the panel's rows appear with sensible `panel_ancestry`/`ancestry_match`. Bump `VERSION`
(minor; the bundle `schema_version` is unchanged — panels nest under the existing `mol_assoc` blocks).

(Legacy EUR panels — GTEx, Broad non-GTEx, PsychENCODE, fetal-brain, EUR HERV — keep their original
download/prep rules and are migrated into the registry with `ancestry: EUR`; their results are
unchanged. New panels should use the framework above. Note for maintainers: after building a new
**FUSION** panel, link it into the dense resource-epoch dir (`stage_fusion_panels.sh`, run on the HPC) —
see the private `docs/MAINTAINER.md`. SMR panels need no such step: `data/smr_panels` is linked into
the epoch as a whole directory.)

## Testing
The pipeline runs inside its conda environment (`pipeline/envs/main.yaml`, plus per-rule envs
materialised by `--use-conda`). From `pipeline/`:
```bash
# 1. Stage the references a config needs (downloads into resdir):
snakemake --configfile prepare_resources.yaml prepare_resources --use-conda -c<N>
# 2. Run a test target (locally or on your own cluster):
snakemake tests/output/results/COAD01chr22/sbayesrc/COAD01chr22.GW.sbayesrc.clean.csv \
  --configfile tests/config_test_sbayesrc.yaml --use-conda -c<N>
```
Use enough cores for multi-threaded rules — Snakemake caps a rule's `threads` at the `-c` value, so
e.g. a 10-thread rule needs `-c10` or higher. To exercise one leaf rule against already-built
upstream outputs: `--allowed-rules <rule> <its download rules> --rerun-triggers mtime`.

## Maintainer integration
Surfacing a contributed method/dataset on the GenoDisc website (the job-submission analysis panel)
and in the user documentation is done by the **maintainer**, using the contributor's filled-in form.
Contributors do not need to touch the web app or the documentation site.
