########
# Import required packages
########

import pandas as pd
from pathlib import Path
import multiprocessing
import hashlib
import sys
import tempfile
import os
import subprocess
import re
import glob

######
# Check genodisc conda env is activated
######

conda_env_name = os.getenv('CONDA_DEFAULT_ENV')
if not conda_env_name == 'genodisc':
  print("Error: The genodisc conda environment must be active when running the pipeline.\nFor more information: https://opain.github.io/GenoDisc/pipeline_readme.html")
  sys.exit(1)

######
# Panel registry (single source of truth for TWAS/PWAS/SMR panels)
######

# Load + strictly validate the molecular-QTL panel registry at parse time. Any
# schema error (unknown field / missing required / invalid vocabulary) aborts the
# run here. The registry drives the panel classifications used below - which panels
# use the dense LD reference, and which TWAS panels feed the gene-based downstream
# - so nothing panel-specific is hard-coded. These module-level names are visible
# to the later-included rule files (e.g. twas_pwas.smk). See
# scripts/panel_registry.py and panels/registry.yaml.
sys.path.insert(0, os.path.join(workflow.basedir, 'scripts'))
import panel_registry as _panel_registry
PANEL_REGISTRY = _panel_registry.load_registry(
    os.path.join(workflow.basedir, 'panels', 'registry.yaml'))
PANEL_REGISTRY_BY_ID = _panel_registry.by_id(PANEL_REGISTRY)
# TWAS/PWAS panels trained on a full (non-HapMap3) reference -> dense '.fusion.' LD.
REGISTRY_DENSE = set(_panel_registry.dense_fusion_ids(PANEL_REGISTRY))
# TWAS panels whose features are NOT genes (splice/HERV/...): excluded from the
# gene-symbol downstream (TWAS-GSEA/DrugTargetor/CMAP) and the pooled gene FDR.
REGISTRY_NON_GENE_TWAS = set(
    e['id'] for e in _panel_registry.panels_for_analysis(PANEL_REGISTRY, 'TWAS')
    if not e.get('gene_based_downstream', True))
# FUSION panels ingested by the framework (registry `ingest` block) rather than a
# bespoke legacy rule. Empty until a panel declares one; see rules/panel_ingest.smk.
REGISTRY_FUSION_ADAPTER_IDS = set(
    e['id'] for e in _panel_registry.adapter_panels(PANEL_REGISTRY)
    if e['ingest']['adapter'] == 'fusion')
# SMR panels whose BESD the framework builds from QTL summary statistics
# (adapter qtl_sumstats_besd; see rules/panel_ingest.smk) and the subset this run
# selected via each entry's config_flag. Run by rules/smr.smk run_registry_smr.
REGISTRY_SMR_ADAPTER_IDS = set(
    e['id'] for e in _panel_registry.smr_adapter_panels(PANEL_REGISTRY))
REGISTRY_SMR_SELECTED = [
    e['id'] for e in _panel_registry.smr_adapter_panels(PANEL_REGISTRY)
    if config.get(e['ingest']['config_flag']) == "T"]
# Framework-ingested TWAS panels this run selected via their config_flag. They
# count as "TWAS enabled" on their own (no legacy twas_panel_* flag needed).
REGISTRY_TWAS_SELECTED = [
    e['id'] for e in _panel_registry.panels_for_analysis(PANEL_REGISTRY, 'TWAS')
    if e.get('ingest') and config.get(e['ingest']['config_flag']) == "T"]

######
# Check config file
######

# Check for missing required configuration parameters
required_config_params = ['outdir', 'config_file', 'gwas_list']
missing_or_invalid_config_params = [param for param in required_config_params if param not in config or config[param] == 'NA']

if missing_or_invalid_config_params:
    # Print an informative message
    print(f"Missing or invalid (set to 'NA') required configuration parameters: {', '.join(missing_or_invalid_config_params)}. Please specify these in the configuration file.")

    # Exit Snakemake gracefully
    sys.exit(1)

# Bivariate LDSC precondition (runs after Snakemake config merge)
gencor_gwas_list_val = config.get('gencor_gwas_list', 'NA')
if gencor_gwas_list_val not in (None, 'NA'):
    if config.get('ldsc', 'F') != 'T':
        print("Error: gencor_gwas_list is set but ldsc is not 'T'; genetic correlation requires LDSC heritability - set ldsc: 'T'.")
        sys.exit(1)

# Within-primary-list rG precondition (same rule: rG requires h2).
if config.get('gencor_within_gwas_list', 'F') == 'T':
    if config.get('ldsc', 'F') != 'T':
        print("Error: gencor_within_gwas_list is 'T' but ldsc is not 'T'; genetic correlation requires LDSC heritability - set ldsc: 'T'.")
        sys.exit(1)

# COJO method flags must be strictly 'T'/'F' (no silent coercion of e.g. 'maybe'
# to off). manc_cojo is newer than cojo, so default an omitted flag to 'F' - an
# absent flag legitimately means "don't run"; only an explicit invalid value errs.
# GCTA-COJO (cojo) and Manc-COJO (manc_cojo) are independent and may both be 'T'.
config.setdefault('manc_cojo', 'F')
for _cojo_flag in ('cojo', 'manc_cojo'):
    if config.get(_cojo_flag, 'F') not in ('T', 'F'):
        print(f"Error: {_cojo_flag} must be 'T' or 'F' (got {config.get(_cojo_flag)!r}).")
        sys.exit(1)

# Effector-gene / coding-annotation preconditions (fail at parse, not silently).
# credible-set coding annotation needs SuSiE credible sets.
if config.get('credset_coding_annot', 'F') == 'T' and config.get('finemap', 'F') != 'T':
    print("Error: credset_coding_annot is 'T' but finemap is not 'T'; credible-set coding annotation requires fine-mapping - set finemap: 'T'.")
    sys.exit(1)
# PoPS needs the MAGMA gene-level step (its own ENSGID MAGMA reuses the gene P-values).
if config.get('pops', 'F') == 'T' and config.get('magma_gene', 'F') != 'T':
    print("Error: pops is 'T' but magma_gene is not 'T'; PoPS requires MAGMA gene-level analysis - set magma_gene: 'T'.")
    sys.exit(1)
# CALDERA needs BOTH PoPS (gene feature) and SuSiE credible sets.
if config.get('caldera', 'F') == 'T':
    _missing = [f for f in ('pops', 'finemap') if config.get(f, 'F') != 'T']
    if _missing:
        print(f"Error: caldera is 'T' but {' and '.join(_missing)} {'is' if len(_missing)==1 else 'are'} not 'T'; CALDERA requires both pops: 'T' and finemap: 'T'.")
        sys.exit(1)

# Pathway enrichment: glob the user's gmt dir at parse time so downstream
# rules can expand() over pathway_gmts. Empty list is fine — the report/
# dependencies gates then turn into no-ops.
pathway_gmt_dir_val = config.get('pathway_gmt_dir', 'NA')
if pathway_gmt_dir_val in (None, 'NA'):
    pathway_gmts = []
else:
    pathway_gmts = sorted(
        os.path.splitext(os.path.basename(f))[0]
        for f in glob.glob(os.path.join(pathway_gmt_dir_val, '*.gmt'))
    )
    if not pathway_gmts:
        print(f"WARNING: pathway_gmt_dir={pathway_gmt_dir_val} contains no *.gmt files.")

# Method flags require pathway_gmt_dir to be set AND their upstream method.
if config.get('magma_pathway', 'F') == 'T':
    if pathway_gmt_dir_val in (None, 'NA'):
        print("Error: magma_pathway is 'T' but pathway_gmt_dir is not set.")
        sys.exit(1)
    if config.get('magma_gene', 'F') != 'T':
        print("Error: magma_pathway is 'T' but magma_gene is not 'T'; MAGMA gene-set analysis requires the MAGMA gene-level step.")
        sys.exit(1)
if config.get('twas_gsea_pathway', 'F') == 'T':
    if pathway_gmt_dir_val in (None, 'NA'):
        print("Error: twas_gsea_pathway is 'T' but pathway_gmt_dir is not set.")
        sys.exit(1)

# Gene-based TWAS-GSEA / DrugTargetor / CMAP steps map TWAS features to gene sets
# by gene symbol, so they need a gene-producing TWAS panel. The HERV panel's
# features are HERVs, not genes (decision D3), so twas_panel_herv does NOT satisfy
# this on its own; the fetal-brain and standard FUSION / PsychENCODE panels do.
# Error rather than silently producing empty enrichment.
_gene_twas_panel = (config.get('twas_panel_fusion', 'F') == 'T'
                    or config.get('twas_panel_psychencode', 'F') == 'T'
                    or config.get('twas_panel_fetal_brain', 'F') == 'T'
                    or any(i not in REGISTRY_NON_GENE_TWAS for i in REGISTRY_TWAS_SELECTED))
_gene_downstream_on = [f for f in ('twas_gsea_drugtargetor',
                                   'twas_gsea_drugtargetor_nondirectional',
                                   'twas_gsea_pathway', 'twas_gsea_cmap')
                       if config.get(f, 'F') == 'T']
if _gene_downstream_on and not _gene_twas_panel:
    print("Error: gene-based TWAS analyses ({}) are enabled but no gene-producing "
          "TWAS panel is set. The HERV panel (twas_panel_herv) contains HERV features, "
          "not genes, so it cannot satisfy these. Enable a gene panel: twas_panel_fusion, "
          "twas_panel_psychencode or twas_panel_fetal_brain.".format(', '.join(_gene_downstream_on)))
    sys.exit(1)

# MAGMA gene-set x tissue interaction (post-hoc de Leeuw 2018 analysis).
magma_interaction_cfg = config.get('magma_interaction', {})
if not isinstance(magma_interaction_cfg, dict):
    print(f"Error: magma_interaction must be a mapping (got {type(magma_interaction_cfg).__name__}).")
    sys.exit(1)
magma_interaction_enabled = magma_interaction_cfg.get('enabled', False)
if magma_interaction_enabled not in (True, False):
    print(f"Error: magma_interaction.enabled must be true or false (got {magma_interaction_enabled!r}).")
    sys.exit(1)
if magma_interaction_enabled:
    if config.get('magma_gene', 'F') != 'T':
        print("Error: magma_interaction.enabled is true but magma_gene is not 'T'; the interaction module reuses magma_gene_level.genes.raw.")
        sys.exit(1)
    if pathway_gmt_dir_val in (None, 'NA'):
        print("Error: magma_interaction.enabled is true but pathway_gmt_dir is not set.")
        sys.exit(1)
    if not pathway_gmts:
        print(f"Error: magma_interaction.enabled is true but pathway_gmt_dir={pathway_gmt_dir_val} contains no *.gmt files.")
        sys.exit(1)
    mss = magma_interaction_cfg.get('min_set_size', 100)
    if not isinstance(mss, int) or isinstance(mss, bool) or mss < 25:
        # MAGMA v1.10 rejects --model interaction-sc-size below 25.
        print(f"Error: magma_interaction.min_set_size must be an int >= 25 (MAGMA hard floor); got {mss!r}.")
        sys.exit(1)
    fdr_thr = magma_interaction_cfg.get('fdr_threshold', 0.05)
    if isinstance(fdr_thr, bool) or not isinstance(fdr_thr, (int, float)) or not (0 < fdr_thr <= 1):
        print(f"Error: magma_interaction.fdr_threshold must be a number in (0, 1] (got {fdr_thr!r}).")
        sys.exit(1)
    nc = magma_interaction_cfg.get('n_cores', 1)
    if not isinstance(nc, int) or isinstance(nc, bool) or nc < 1:
        print(f"Error: magma_interaction.n_cores must be an int >= 1 (got {nc!r}).")
        sys.exit(1)
    fpt = magma_interaction_cfg.get('followup_p_threshold', 1e-4)
    if isinstance(fpt, bool) or not isinstance(fpt, (int, float)) or not (0 < fpt <= 1):
        print(f"Error: magma_interaction.followup_p_threshold must be a number in (0, 1] (got {fpt!r}).")
        sys.exit(1)
    bpt = magma_interaction_cfg.get('bias_flag_p_threshold', 1e-3)
    if isinstance(bpt, bool) or not isinstance(bpt, (int, float)) or not (0 < bpt <= 1):
        print(f"Error: magma_interaction.bias_flag_p_threshold must be a number in (0, 1] (got {bpt!r}).")
        sys.exit(1)
    bmt = magma_interaction_cfg.get('bias_flag_min_tissues', 5)
    if not isinstance(bmt, int) or isinstance(bmt, bool) or bmt < 1:
        print(f"Error: magma_interaction.bias_flag_min_tissues must be an int >= 1 (got {bmt!r}).")
        sys.exit(1)
    td = magma_interaction_cfg.get('tmpdir', 'auto')
    if not isinstance(td, str) or not td:
        print(f"Error: magma_interaction.tmpdir must be a non-empty string (got {td!r}); use 'auto' to auto-select.")
        sys.exit(1)

# Set outdir parameter
outdir=config['outdir']

# Set resource directory
resdir = config.get('resdir', None)
if resdir is None or resdir == 'NA':
    resdir = 'resources'

# Set chromosomes to analyse
chromosomes = config.get("chromosomes", list(range(1, 23)))

# Pinned commit SHAs for the GitHub-installed R packages. Encoded into the
# install rules' marker filenames below so that bumping a SHA changes the
# expected output and forces a reinstall. (The markers live in the shared
# resdir; from a fresh job dir Snakemake has no code-provenance to notice the
# SHA changed in the shell command, so a plain 'install_*.done' marker would be
# treated as up-to-date and the reinstall silently skipped.)
# NOTE: bump to the new GenoUtils SHA after pushing the removed-variant / raw-Manhattan
# change (forks/GenoUtils) so install_genoutils installs the cleaner that writes
# <gwas>.cleaned.removed.gz, <gwas>.cleaned.retained.gz and <gwas>.cleaned.manhattan_raw.rds.
# The sumstat_prep_i outputs added in rules/sumstat_qc.smk require this cleaner; do not apply
# that rule change until this SHA is bumped (and the commit pushed), or dev runs will fail on
# missing outputs.
GENOUTILS_SHA = "3a5a021d899df685f54d99f3cfa30b032e13dcfd"  # removed-variant file carries reported FREQ/INFO; was 06e1b10ff860e42d6b661e5108512d2809d80a13 (strand-ambiguous resolution)
LME4QTL_SHA = "0c173ea8d8386b205f62ad642698519a861650b4"

########
# Create required functions
########

def get_current_version():
    out = subprocess.run(
        ["git", "-c", "safe.directory=*", "describe", "--tags"],
        cwd=workflow.basedir,
        capture_output=True, text=True,
    )
    if out.returncode != 0:
        raise ValueError(f"git describe failed: {out.stderr.strip()}")
    tag = out.stdout.strip()
    m = re.match(r"v?(\d+)\.(\d+)", tag)
    if not m:
        raise ValueError(f"Git tag {tag!r} has no valid version format.")
    return int(m.group(1)), int(m.group(2))

def read_last_version():
    if os.path.exists(last_version_file):
        with open(last_version_file, "r") as file:
            major, minor = file.read().strip().split('.')
            return int(major), int(minor)
    return 0, 0  # Default to 0.0 if file does not exist

def write_last_version(major, minor):
    with open(last_version_file, "w") as file:
        file.write(f"{major}.{minor}")

########
# Check for repo version updates
########

# If there has been a change to the major or minor version numbers, we will rerun the entire pipeline

# Define the path for storing the last known version. Stored PER JOB (outdir),
# not in the shared resdir: with per-job pipeline-version pinning (the web app
# pins each submission to a release and reruns reuse it), a job dir always
# re-runs the version it was created with, so a per-job stamp keeps this guard
# correct AND stops it firing spuriously when different pinned versions run
# concurrently against the same shared resdir. (resdir/last_version.txt is left
# alone as a separate resource-set stamp, recorded in the results manifest.)
os.makedirs(resdir, exist_ok=True)
os.makedirs(outdir, exist_ok=True)
last_version_file = f"{outdir}/last_version.txt"

# Access overwrite flag from config
overwrite = config.get("overwrite", "false").lower() == "true"

# Main logic to check version and decide on execution
current_major, current_minor = get_current_version()
last_major, last_minor = read_last_version()

# Check if the last version is 0.0, proceed without requiring overwrite
if last_major == 0 and last_minor == 0:
    print(f"Initial version setup detected. Updating to v{current_major}.{current_minor}.")
    write_last_version(current_major, current_minor)
else:
    # Check for both major and minor version changes
    if current_major != last_major or current_minor != last_minor:
        if not overwrite:
            print(f"Change in version of GenoDisc detected from v{last_major}.{last_minor} to v{current_major}.{current_minor}. Use --config overwrite=true to proceed.")
            sys.exit(1)
        else:
            print("Proceeding with version update due to overwrite=true config.")
            write_last_version(current_major, current_minor)  # Update the stored version

####
# Download BioMart gene annotations
####

rule download_biomart:
  output:
    f"{resdir}/data/biomart/biomart_genes_grch37.tsv",
    f"{resdir}/data/biomart/gene_locations.tsv"
  benchmark:
    f"{resdir}/benchmarks/download_biomart.tsv"
  params:
    resdir=resdir
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/download_biomart.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/download_biomart.R --pipeline_dir {workflow.basedir} --resdir {params.resdir} > {log} 2>&1"

####
# Download recombination rate maps (Pickrell HapMap-interpolated, GRCh37)
####

rule download_recomb_map:
  output:
    f"{resdir}/data/recomb_maps/chr{{chr}}.interpolated_genetic_map.gz"
  benchmark:
    f"{resdir}/benchmarks/download_recomb_map_chr{{chr}}.tsv"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_recomb_map_chr{{chr}}.log"
  shell:
    "(mkdir -p {params.resdir}/data/recomb_maps/; "
    "wget --no-check-certificate -O {output} "
    "https://raw.githubusercontent.com/joepickrell/1000-genomes-genetic-maps/master/interpolated_from_hapmap/chr{wildcards.chr}.interpolated_genetic_map.gz) > {log} 2>&1"

####
# Download liftover and GRCh 37 to 38 and 36 track
####

# Download liftover
rule install_liftover:
  output:
    touch(f"{resdir}/software/install_liftover.done")
  benchmark:
    f"{resdir}/benchmarks/install_liftover.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/install_liftover.log"
  shell:
    "(mkdir -p {params.resdir}/software/liftover/; wget --no-check-certificate -O {params.resdir}/software/liftover/liftover https://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/liftOver) > {log} 2>&1"

# Download liftover track
rule download_liftover_track:
  output:
    touch(f"{resdir}/software/download_liftover_track.done")
  benchmark:
    f"{resdir}/benchmarks/download_liftover_track.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_liftover_track.log"
  shell:
    "(mkdir -p {params.resdir}/data/liftover/; wget --no-check-certificate -O {params.resdir}/data/liftover/hg19ToHg38.over.chain.gz ftp://hgdownload.cse.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz; wget --no-check-certificate -O {params.resdir}/data/liftover/hg19ToHg18.over.chain.gz ftp://hgdownload.cse.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg18.over.chain.gz) > {log} 2>&1"

####
# Download and format 1000 Genomes + HGDP reference data
####

# Download the prebuilt dense 1KG+HGDP reference (6 super-populations: EUR/EAS/AFR/AMR/CSA/MID).
# No conda directive on purpose: this runs in the orchestrator (genodisc) env where gdown is installed.
# Dense 1KG+HGDP reference INCLUDING strand-ambiguous (A/T, C/G) SNPs (GenoPred
# docs/pipeline_1kg_hgdp_prep.Rmd, "All common SNPs"); same layout as the earlier
# non-ambiguous genopred_dense_1kg_hgdp.tar.gz (gdown 15GCDTwRaGcYoGlZRN26kQ5blBKwnlvsr),
# which resource epochs "dense"/"legacy" were built from. This one defines epoch "dense_ambig".
rule download_1kg_hgdp:
  output:
    touch(f"{resdir}/data/1kg_hgdp/download_1kg_hgdp.done")
  benchmark:
    f"{resdir}/benchmarks/download_1kg_hgdp.tsv"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_1kg_hgdp.log"
  shell:
    # Uses the staged tarball (data/<tarball>, shared across epochs) when present,
    # otherwise downloads it.
    "(set -e; mkdir -p {params.resdir}/data/1kg_hgdp; "
    "if [ -s {params.resdir}/data/genopred_dense_incl_ambig_1kg_hgdp.tar.gz ]; then "
    "tar -xzf {params.resdir}/data/genopred_dense_incl_ambig_1kg_hgdp.tar.gz -C {params.resdir}/data/1kg_hgdp/; "
    "else "
    "gdown --id 1Jal9ns-rO-j21kBVMwVz8KaSS0kRIt6E -O {params.resdir}/data/1kg_hgdp/genopred_dense_incl_ambig_1kg_hgdp.tar.gz; "
    "tar -xzf {params.resdir}/data/1kg_hgdp/genopred_dense_incl_ambig_1kg_hgdp.tar.gz -C {params.resdir}/data/1kg_hgdp/; "
    "rm {params.resdir}/data/1kg_hgdp/genopred_dense_incl_ambig_1kg_hgdp.tar.gz; "
    "fi) > {log} 2>&1"

rule prep_1kg:
  input:
    rules.download_1kg_hgdp.output,
    f"{resdir}/data/ldsc/w_hm3.snplist"
  resources:
    mem_mb=20000
  output:
    touch(f"{resdir}/data/1kg_hgdp/prep_1kg.done")
  benchmark:
    f"{resdir}/benchmarks/prep_1kg.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/prep_1kg.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/prep_1kg.R --resdir {params.resdir} > {log} 2>&1"

####
# Download LDSC
####

# Install LDSC
rule install_ldsc:
  output:
    directory(f"{resdir}/software/ldsc/")
  benchmark:
    f"{resdir}/benchmarks/install_ldsc.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_ldsc.log"
  shell:
    "(git clone https://github.com/bulik/ldsc.git {output}; \
    cd {output}; \
    git reset --hard aa33296abac9569a6422ee6ba7eb4b902422cc74) > {log} 2>&1"

# Download LDSC reference data
rule download_ldsc_scores:
  output:
    f"{resdir}/data/ldsc/eur_w_ld_chr/10.l2.ldscore.gz"
  benchmark:
    f"{resdir}/benchmarks/download_ldsc_scores.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_ldsc_scores.log"
  shell:
    "(mkdir -p {params.resdir}/data/ldsc; wget --no-check-certificate -O {params.resdir}/data/ldsc/eur_w_ld_chr.tar.gz https://zenodo.org/record/8182036/files/eur_w_ld_chr.tar.gz?download=1; tar -xf {params.resdir}/data/ldsc/eur_w_ld_chr.tar.gz -C {params.resdir}/data/ldsc; rm {params.resdir}/data/ldsc/eur_w_ld_chr.tar.gz) > {log} 2>&1"

rule download_ldsc_hm3:
  output:
    f"{resdir}/data/ldsc/w_hm3.snplist"
  benchmark:
    f"{resdir}/benchmarks/download_ldsc_hm3.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_ldsc_hm3.log"
  shell:
    "(mkdir -p {params.resdir}/data/ldsc; wget --no-check-certificate -O {params.resdir}/data/ldsc/w_hm3.snplist.gz https://zenodo.org/record/7773502/files/w_hm3.snplist.gz?download=1; gzip -d {params.resdir}/data/ldsc/w_hm3.snplist.gz) > {log} 2>&1"

# PanUKB per-population LDSC LD scores (UKBB.{POP}.rsid.l2.*), for non-EUR SNP-h2.
# One genome-wide set per super-population (EUR/EAS/AFR/AMR/CSA/MID), used with
# ldsc.py --ref-ld/--w-ld (NOT --ref-ld-chr). EUR h2 keeps using eur_w_ld_chr
# (above) so existing EUR results are unchanged; these cover the other ancestries.
rule download_ldscores_panukb:
  output:
    touch(f"{resdir}/data/ld_scores/download_ldscores_panukb.done")
  benchmark:
    f"{resdir}/benchmarks/download_ldscores_panukb.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_ldscores_panukb.log"
  shell:
    "(mkdir -p {params.resdir}/data/ld_scores; wget --no-check-certificate -O {params.resdir}/data/ld_scores/ld_scores.tar.gz https://zenodo.org/records/10666891/files/ld_scores.tar.gz?download=1; tar -xf {params.resdir}/data/ld_scores/ld_scores.tar.gz -C {params.resdir}/data/ld_scores; rm {params.resdir}/data/ld_scores/ld_scores.tar.gz) > {log} 2>&1"

# Download GCTA
rule download_gcta:
  output:
    directory(f'{resdir}/software/gcta/gcta_v1.94.0Beta_linux_kernel_3_x86_64/')
  benchmark:
    f"{resdir}/benchmarks/download_gcta.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_gcta.log"
  shell:
    "(mkdir -p {params.resdir}/software/gcta; wget -O {params.resdir}/software/gcta/gcta_v1.94.0Beta_linux_kernel_3_x86_64.zip https://yanglab.westlake.edu.cn/software/gcta/bin/gcta_v1.94.0Beta_linux_kernel_3_x86_64.zip; unzip {params.resdir}/software/gcta/gcta_v1.94.0Beta_linux_kernel_3_x86_64.zip -d {params.resdir}/software/gcta; rm {params.resdir}/software/gcta/gcta_v1.94.0Beta_linux_kernel_3_x86_64.zip) > {log} 2>&1"

# Download Manc-COJO (flag: manc_cojo). Single-ancestry stepwise selection that
# reproduces GCTA-COJO but is reported >100x faster; run alongside GCTA-COJO
# pending a comparison (GCTA remains the default/packaged method). Pinned to the
# official v1.1.0 release binary (statically-linked x86-64 ELF, no glibc dep) with
# its sha256 verified (-c) so a silent upstream re-release is caught. Manc-COJO is
# GPLv3. Invoked by absolute path from rule manc_cojo (like the GCTA binary).
MANCCOJO_SHA256 = "6f90654b1cb2e884a40a19ecc65c83618c1aae6ab003ed0fd0fbaabec8b6fe61"

rule download_manc_cojo:
  output:
    f"{resdir}/software/manc_cojo/manc_cojo_v1.1.0"
  benchmark:
    f"{resdir}/benchmarks/download_manc_cojo.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    sha256=MANCCOJO_SHA256
  log:
    f"{resdir}/logs/download_manc_cojo.log"
  shell:
    "(mkdir -p {params.resdir}/software/manc_cojo; "
    "wget -O {params.resdir}/software/manc_cojo/manc_cojo_v1.1.0 "
    "https://github.com/light156/multi-ancestry-COJO/releases/download/v1.1.0/manc_cojo; "
    "chmod +x {params.resdir}/software/manc_cojo/manc_cojo_v1.1.0; "
    # Provenance: print the Manc-COJO banner, then verify the pinned sha256.
    "{params.resdir}/software/manc_cojo/manc_cojo_v1.1.0 --help 2>&1 | grep -m1 -i 'conditional and joint' || true; "
    "echo '{params.sha256}  {params.resdir}/software/manc_cojo/manc_cojo_v1.1.0' | sha256sum -c -"
    ") > {log} 2>&1"

# Download GCTB (for SBayesRC). Official static Linux binary from the GCTB site
# (cnsgenomics redirects to gctbhub). Deliberately the current v2.5.5 release,
# not GenoPred's 2.5.2 and not the GitHub SBayesRC R package.
rule download_gctb:
  output:
    directory(f'{resdir}/software/gctb/gctb_2.5.5_Linux/')
  benchmark:
    f"{resdir}/benchmarks/download_gctb.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_gctb.log"
  shell:
    "(mkdir -p {params.resdir}/software/gctb; wget -O {params.resdir}/software/gctb/gctb_2.5.5_Linux.zip https://cnsgenomics.com/software/gctb/download/gctb_2.5.5_Linux.zip; unzip -o {params.resdir}/software/gctb/gctb_2.5.5_Linux.zip -d {params.resdir}/software/gctb; rm {params.resdir}/software/gctb/gctb_2.5.5_Linux.zip) > {log} 2>&1"

# Download SBayesRC eigen-decomposed LD reference (per population) from the
# official GCTB site. The eigen LD is UK-Biobank-derived — download from source
# (do not re-host). Each zip unpacks to ukb<POP>_HM3/{ldm.info,snp.info,block*.eigen.bin};
# we rename it to <POP>/.
rule download_sbayesrc_ref:
  output:
    f"{resdir}/data/sbayesrc_ref/{{population}}/ldm.info"
  benchmark:
    f"{resdir}/benchmarks/download_sbayesrc_ref-{{population}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_sbayesrc_ref-{{population}}.log"
  shell:
    "(mkdir -p {params.resdir}/data/sbayesrc_ref; "
    "rm -rf {params.resdir}/data/sbayesrc_ref/{wildcards.population}; "
    "wget -O {params.resdir}/data/sbayesrc_ref/ukb{wildcards.population}_HM3.zip "
    "https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0/LD/HapMap3/ukb{wildcards.population}_HM3.zip; "
    "unzip -q {params.resdir}/data/sbayesrc_ref/ukb{wildcards.population}_HM3.zip -d {params.resdir}/data/sbayesrc_ref; "
    "mv {params.resdir}/data/sbayesrc_ref/ukb{wildcards.population}_HM3 {params.resdir}/data/sbayesrc_ref/{wildcards.population}; "
    "rm {params.resdir}/data/sbayesrc_ref/ukb{wildcards.population}_HM3.zip) > {log} 2>&1"

# Download SBayesRC functional annotation (S-LDSC BaselineLD v2.2) from the
# official GCTB site; unpacks to annot_baseline2.2.txt.
rule download_sbayesrc_annot:
  output:
    f"{resdir}/data/sbayesrc_annot/annot_baseline2.2.txt"
  benchmark:
    f"{resdir}/benchmarks/download_sbayesrc_annot.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_sbayesrc_annot.log"
  shell:
    "(mkdir -p {params.resdir}/data/sbayesrc_annot; "
    "wget -O {params.resdir}/data/sbayesrc_annot/annot_baseline2.2.zip "
    "https://gctbhub.cloud.edu.au/data/SBayesRC/resources/v2.0/Annotation/annot_baseline2.2.zip; "
    "unzip -o {params.resdir}/data/sbayesrc_annot/annot_baseline2.2.zip -d {params.resdir}/data/sbayesrc_annot; "
    "rm {params.resdir}/data/sbayesrc_annot/annot_baseline2.2.zip) > {log} 2>&1"

# SBayesRC-author eigen-LD panel used by the SBayesRC R package (sbayesrc_r).
# This is a DIFFERENT build from the gctb-binary method's official gctbhub refs
# (148 blocks vs 591); it is what the R package v0.2.6 expects. Downloaded from
# the SBayesRC authors' Google Drive via gdown (as GenoPred does; gdown must be
# available in the env). On CREATE this is usually skipped by pointing
# sbayesrc_r_ldref at GenoPred's already-staged copy.
sbayesrc_r_ref_dev_urls = {
    'EUR': '1HkxMT2UJKK__TfqNcZQoO7Q9XGnVtI28',
    'EAS': '1qytY1H3ZracD2OoyqjsPjsTjxl9qdQ-c',
    'AFR': '1kPOp2mc1odJBInd66sC40aKNwOhC--5A',
}

rule download_sbayesrc_r_ref:
  output:
    f"{resdir}/data/sbayesrc_r_ref/{{population}}/ldm.info"
  benchmark:
    f"{resdir}/benchmarks/download_sbayesrc_r_ref-{{population}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    id=lambda w: sbayesrc_r_ref_dev_urls.get(w.population)
  log:
    f"{resdir}/logs/download_sbayesrc_r_ref-{{population}}.log"
  shell:
    "(mkdir -p {params.resdir}/data/sbayesrc_r_ref; "
    "rm -rf {params.resdir}/data/sbayesrc_r_ref/{wildcards.population}; "
    "gdown {params.id} -O {params.resdir}/data/sbayesrc_r_ref/{wildcards.population}.xz; "
    "tar -xJf {params.resdir}/data/sbayesrc_r_ref/{wildcards.population}.xz -C {params.resdir}/data/sbayesrc_r_ref/; "
    "mv {params.resdir}/data/sbayesrc_r_ref/ukb{wildcards.population}_HM3 {params.resdir}/data/sbayesrc_r_ref/{wildcards.population}; "
    "rm {params.resdir}/data/sbayesrc_r_ref/{wildcards.population}.xz) > {log} 2>&1"

# Install the SBayesRC R package (zhilizheng, v0.2.6) into the sbayesrc_r conda
# env for the sbayesrc_r method.
rule install_sbayesrc_rpkg:
  input:
    f"{workflow.basedir}/envs/sbayesrc_r.yaml"
  output:
    touch(f"{resdir}/software/install_sbayesrc_rpkg.done")
  benchmark:
    f"{resdir}/benchmarks/install_sbayesrc_rpkg.tsv"
  conda:
    "../envs/sbayesrc_r.yaml"
  log:
    f"{resdir}/logs/install_sbayesrc_rpkg.log"
  shell:
    # Idempotent: only (re)install when SBayesRC isn't already available in this
    # conda env's library, so re-runs don't recompile the package every time
    # (mirrors the guard on install_genoutils).
    "Rscript -e 'if (!requireNamespace(\"SBayesRC\", quietly = TRUE)) install.packages(\"https://github.com/zhilizheng/SBayesRC/releases/download/v0.2.6/SBayesRC_0.2.6.tar.gz\", repos = NULL, type = \"source\")' > {log} 2>&1"

# Download the LDAK binary for SumHer SNP-heritability (flag: sumher). Pinned to
# a specific commit SHA (NOT main) for reproducibility: dougspeed re-versions the
# Linux executable on every change (ldak7.XX.linux) and main moves. LDAK is GPLv3.
# ldak7.01.linux @ 8934ac2 prints "Version 6" and accepts the SumHer flags used.
# The sha256 is pinned (verified with -c) so a silent upstream change is caught.
# sumher_ldak=NA uses this staged copy.
LDAK_SHA256 = "c40268ad5e24d4de6ba64876e22411181f894e45637aad2f7ed89babcef7cbec"

rule download_ldak:
  output:
    f"{resdir}/software/ldak/ldak7.01.linux"
  benchmark:
    f"{resdir}/benchmarks/download_ldak.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    sha256=LDAK_SHA256
  log:
    f"{resdir}/logs/download_ldak.log"
  shell:
    "(mkdir -p {params.resdir}/software/ldak; "
    "wget -O {params.resdir}/software/ldak/ldak7.01.linux "
    "https://github.com/dougspeed/LDAK/raw/8934ac25b2264e926219da52c05beddd29a6546a/ldak7.01.linux; "
    "chmod +x {params.resdir}/software/ldak/ldak7.01.linux; "
    # Provenance: print the LDAK version banner, then verify the pinned sha256.
    "{params.resdir}/software/ldak/ldak7.01.linux 2>&1 | grep -m1 Version || true; "
    "echo '{params.sha256}  {params.resdir}/software/ldak/ldak7.01.linux' | sha256sum -c -"
    ") > {log} 2>&1"

# Download pre-computed BLD-LDAK HapMap3 tagging files for SumHer from the LDAK
# author's site. rsID-keyed, ~1.0-1.2M HapMap3 predictors per population. Pops are
# LDAK codes gbr/eas/sas/afr (the sumher rule maps EUR->gbr, EAS->eas, SAS->sas,
# AFR->afr). sumher_ref=NA uses this staged copy. Checksums are verified (-c) for
# pops whose sha256 has been pinned below (non-institutional host — detect drift);
# unpinned pops only log their sha256 until a first download pins them.
SUMHER_TAGGING_SHA256 = {
    'gbr': '3870005be192bc8978c0ee051dc835a4097600d87b0f004d1aea03a474ddea44',
    # 'eas', 'sas', 'afr' pinned on first download (sha256 logged until then).
}

rule download_sumher_tagging:
  output:
    f"{resdir}/data/sumher_tagging/bld_ldak/hapmap/{{ldakpop}}/bld.ldak.hapmap.{{ldakpop}}.tagging"
  benchmark:
    f"{resdir}/benchmarks/download_sumher_tagging-{{ldakpop}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    sha256=lambda w: SUMHER_TAGGING_SHA256.get(w.ldakpop, "")
  log:
    f"{resdir}/logs/download_sumher_tagging-{{ldakpop}}.log"
  shell:
    "(mkdir -p {params.resdir}/data/sumher_tagging/bld_ldak/hapmap/{wildcards.ldakpop}; "
    "wget -O {params.resdir}/data/sumher_tagging/bld_ldak/hapmap/{wildcards.ldakpop}/bld.ldak.hapmap.{wildcards.ldakpop}.tagging.gz "
    "https://genetics.ghpc.au.dk/doug/TaggingFiles/bld.ldak.hapmap.{wildcards.ldakpop}.tagging.gz; "
    "gunzip -f {params.resdir}/data/sumher_tagging/bld_ldak/hapmap/{wildcards.ldakpop}/bld.ldak.hapmap.{wildcards.ldakpop}.tagging.gz; "
    "F={params.resdir}/data/sumher_tagging/bld_ldak/hapmap/{wildcards.ldakpop}/bld.ldak.hapmap.{wildcards.ldakpop}.tagging; "
    "sha256sum $F; "
    "if [ -n '{params.sha256}' ]; then echo '{params.sha256}  '$F | sha256sum -c -; fi) > {log} 2>&1"

# Install GenoUtils
rule install_genoutils:
  input:
    f"{workflow.basedir}/envs/main.yaml"
  output:
    touch(f"{resdir}/software/install_genoutils.{GENOUTILS_SHA}.done")
  params:
    sha=GENOUTILS_SHA,
    # Install GenoUtils into a per-SHA library (not into the shared conda env) so
    # each pipeline version resolves the exact GenoUtils it pins. Bumping the SHA
    # never overwrites the GenoUtils that older versions use. sumstat_prep_i points
    # R_LIBS_USER at the matching dir.
    libdir=f"{resdir}/software/genoutils/{GENOUTILS_SHA}"
  benchmark:
    f"{resdir}/benchmarks/install_genoutils.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_genoutils.log"
  shell:
    # Idempotent: only install when GenoUtils isn't already in the per-SHA lib.
    # devtools::install_github on an already-installed SHA takes a buggy "skip"
    # path (rlang/devtools trace_format error -> non-zero exit) that fails the
    # rule even though the package is present; the requireNamespace guard avoids
    # calling install_github at all in that case, so the rule stays green.
    "mkdir -p {params.libdir} && "
    "Rscript --vanilla -e '.libPaths(c(\"{params.libdir}\", .libPaths())); if (!requireNamespace(\"GenoUtils\", lib.loc = \"{params.libdir}\", quietly = TRUE)) devtools::install_github(\"opain/GenoUtils@{params.sha}\", lib = \"{params.libdir}\", upgrade = \"never\")' > {log} 2>&1"

####
# Download MAGMA
####

# MAGMA v1.10 (linux). The SURFdrive URL carries no version or checksum, so the
# extracted binary's sha256 is pinned (verified with -c) to catch a silent upstream
# change and guarantee the version per run. Bump both the version comment and the
# hash together if MAGMA is deliberately updated.
MAGMA_SHA256 = "cfaf44469064d3b4b6717cea11666b9754d0250950d35ce290d059327ae5a583"

rule download_magma:
  output:
    f"{resdir}/software/magma/magma"
  benchmark:
    f"{resdir}/benchmarks/download_magma.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    sha256=MAGMA_SHA256
  log:
    f"{resdir}/logs/download_magma.log"
  shell:
    "(rm -rf {params.resdir}/software/magma; \
    wget -O {params.resdir}/software/magma.zip https://vu.data.surfsara.nl/index.php/s/zkKbNeNOZAhFXZB/download; \
    unzip {params.resdir}/software/magma.zip -d {params.resdir}/software/magma; \
    rm {params.resdir}/software/magma.zip; \
    chmod +x {params.resdir}/software/magma/magma; \
    {params.resdir}/software/magma/magma --version 2>&1 | grep -m1 -i version || true; \
    echo '{params.sha256}  {params.resdir}/software/magma/magma' | sha256sum -c -) > {log} 2>&1"

####
# Download MAGMA gene locations
####

rule download_magma_gene_loc:
  output:
    f"{resdir}/data/magma/NCBI37.3.gene.loc"
  benchmark:
    f"{resdir}/benchmarks/download_magma_gene_loc.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_magma_gene_loc.log"
  shell:
    "(rm -rf {params.resdir}/data/magma; \
    wget -O {params.resdir}/data/magma.zip https://vu.data.surfsara.nl/index.php/s/Pj2orwuF2JYyKxq/download; \
    unzip {params.resdir}/data/magma.zip -d {params.resdir}/data/magma; \
    rm {params.resdir}/data/magma.zip) > {log} 2>&1"

####
# Download MAGMA reference
####

rule download_magma_ref:
  output:
    f"{resdir}/data/magma_ref/g1000_eur.bed"
  benchmark:
    f"{resdir}/benchmarks/download_magma_ref.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_magma_ref.log"
  shell:
    "(rm -rf {params.resdir}/data/magma_ref; \
    wget -O {params.resdir}/data/magma.zip https://vu.data.surfsara.nl/index.php/s/VZNByNwpD8qqINe/download; \
    unzip {params.resdir}/data/magma.zip -d {params.resdir}/data/magma_ref; \
    rm {params.resdir}/data/magma.zip) > {log} 2>&1"

####
# Create MAGMA annotation file
####

rule magma_annot:
  input:
    rules.download_magma.output,
    rules.download_magma_gene_loc.output,
    rules.prep_1kg.output
  output:
    f"{resdir}/data/magma/NCBI37.3.genes.annot"
  benchmark:
    f"{resdir}/benchmarks/magma_annot.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/magma_annot.log"
  shell:
    # Built from the dense 1KG+HGDP panel (EUR merge). The variant set is identical
    # across populations, so this single annotation serves every ancestry; only the
    # per-pop LD reference (--bfile in magma_gene_level) differs.
    "{params.resdir}/software/magma/magma \
      --annotate window=35,10 \
    	--snp-loc {params.resdir}/data/magma_ref/1kg_hgdp_EUR.bim \
    	--gene-loc {params.resdir}/data/magma/NCBI37.3.gene.loc \
    	--out {params.resdir}/data/magma/NCBI37.3 > {log} 2>&1"

####
# Download ATC codes
####

rule download_atc:
  output:
    f"{resdir}/data/atc/atc_20220201.txt"
  benchmark:
    f"{resdir}/benchmarks/download_atc.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_atc.log"
  shell:
    "(rm -rf {params.resdir}/data/atc; \
    wget -O {params.resdir}/data/2022-02-01-v3extracts.zip https://www.pbs.gov.au/downloads/2022/02/2022-02-01-v3extracts.zip; \
    mkdir -p {params.resdir}/data/atc; \
    unzip {params.resdir}/data/2022-02-01-v3extracts.zip -d {params.resdir}/data/atc; \
    rm {params.resdir}/data/2022-02-01-v3extracts.zip) > {log} 2>&1"

####
# Download and format DrugTargetor database
####

rule download_drug_targetor:
  output:
    f"{resdir}/data/drug_targetor/wholedatabase_for_targetor"
  benchmark:
    f"{resdir}/benchmarks/download_drug_targetor.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_drug_targetor.log"
  shell:
    "(mkdir -p {params.resdir}/data/drug_targetor/; \
    wget -O {params.resdir}/data/drug_targetor/wholedatabase_for_targetor https://github.com/hagax8/drugtargetor/raw/master/wholedatabase_for_targetor) > {log} 2>&1"

rule format_drug_targetor:
  input:
    rules.download_drug_targetor.output,
    rules.download_magma_gene_loc.output
  output:
    f"{resdir}/data/drug_targetor/wholedatabase_for_targetor.gmt",
    f"{resdir}/data/drug_targetor/wholedatabase_for_targetor_symbols.gmt"
  benchmark:
    f"{resdir}/benchmarks/format_drug_targetor.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/format_drug_targetor.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_drug_targetor.R --pipeline_dir {workflow.basedir} --resdir {params.resdir} > {log} 2>&1"

####
# Download and format GTEx TPM data
####

rule prep_tissue_exp:
  input:
    rules.download_magma_gene_loc.output
  output:
    f"{resdir}/data/gtex/GTEx_v8_group.tsv"
  params:
    resdir=resdir
  benchmark:
    f"{resdir}/benchmarks/prep_tissue_exp.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/prep_tissue_exp.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/prep_tissue_exp.R --pipeline_dir {workflow.basedir} --resdir {params.resdir} > {log} 2>&1"

####
# Download and format BrainSpan developmental expression (FUMA-consistent covariates)
####

rule download_brainspan:
  output:
    f"{resdir}/data/brainspan/genes_matrix_csv.zip"
  params:
    resdir=resdir
  benchmark:
    f"{resdir}/benchmarks/download_brainspan.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/download_brainspan.log"
  shell:
    "(mkdir -p {params.resdir}/data/brainspan; \
    wget -O {output}.tmp https://www.brainspan.org/api/v2/well_known_file_download/267666525; \
    echo 'a35f79af580e4bde5bdfa00e6482885f  {output}.tmp' | md5sum -c - && mv {output}.tmp {output}) > {log} 2>&1"

rule prep_brainspan_exp:
  input:
    zip=rules.download_brainspan.output,
    gene_loc=ancient(rules.download_magma_gene_loc.output)
  output:
    f"{resdir}/data/brainspan/BrainSpan_dev_stage.tsv",
    f"{resdir}/data/brainspan/BrainSpan_age.tsv",
    f"{resdir}/data/brainspan/BrainSpan_labels.tsv"
  params:
    resdir=resdir
  benchmark:
    f"{resdir}/benchmarks/prep_brainspan_exp.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/prep_brainspan_exp.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/prep_brainspan_exp.R --zip {input.zip} --gene_loc {input.gene_loc} --out_dir {params.resdir}/data/brainspan > {log} 2>&1"

####
# Download software required for TWAS-related analysis
####

# Install fusion
rule install_fusion:
  output:
    directory(f"{resdir}/software/fusion/")
  benchmark:
    f"{resdir}/benchmarks/install_fusion.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_fusion.log"
  shell:
    "(git clone https://github.com/opain/fusion_twas.git {output}; \
    cd {output}; \
    git reset --hard 4635dd1aeafabafd5c062d2e9002e37e129a043d) > {log} 2>&1"

# Download plink2R
rule download_plink2R:
  input:
    rules.install_fusion.output
  output:
    f"{resdir}/software/plink2R/plink2R-master/data.bed"
  benchmark:
    f"{resdir}/benchmarks/download_plink2R.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_plink2R.log"
  shell:
    "(rm -rf {params.resdir}/software/plink2R; \
    mkdir -p {params.resdir}/software/plink2R; \
    wget -O {params.resdir}/software/plink2R/master.zip https://github.com/gabraham/plink2R/archive/master.zip; \
    unzip {params.resdir}/software/plink2R/master.zip -d {params.resdir}/software/plink2R) > {log} 2>&1"

# Install plink2R
rule install_plink2R:
  input:
    rules.download_plink2R.output,
    f"{workflow.basedir}/envs/main.yaml"
  output:
    touch(f"{resdir}/software/install_plink2R")
  benchmark:
    f"{resdir}/benchmarks/install_plink2R.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/install_plink2R.log"
  shell:
    "Rscript --vanilla -e 'install.packages(\"{params.resdir}/software/plink2R/plink2R-master/plink2R/\",repos=NULL)' > {log} 2>&1"

# Install SNP-weights pipeline repo
rule install_snp_weight_pipe:
  output:
    directory(f"{resdir}/software/Calculating-FUSION-TWAS-weights-pipeline/")
  benchmark:
    f"{resdir}/benchmarks/install_snp_weight_pipe.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_snp_weight_pipe.log"
  shell:
    "(git clone https://github.com/opain/Calculating-FUSION-TWAS-weights-pipeline.git {output}; \
    cd {output}; \
    git reset --hard ab15a41e4568107f29bc5a538ea016a554d58589) > {log} 2>&1"

####
# Download data for TWAS related analysis
####

# Download PsychENCODE SNP-weights
rule download_psychENCODE_weights:
  output:
    touch(f"{resdir}/data/download_psychENCODE_weights.done")
  benchmark:
    f"{resdir}/benchmarks/download_psychENCODE_weights.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_psychENCODE_weights.log"
  shell:
    "(mkdir -p {params.resdir}/data/fusion_snp_weights/psychencode; \
    wget -O {params.resdir}/data/fusion_snp_weights/psychencode/PEC_TWAS_weights.tar.gz http://resource.psychencode.org/Datasets/Derived/PEC_TWAS_weights.tar.gz; \
    mkdir -p {params.resdir}/data/fusion_snp_weights/psychencode/psychencode; \
    tar xvzf {params.resdir}/data/fusion_snp_weights/psychencode/PEC_TWAS_weights.tar.gz -C {params.resdir}/data/fusion_snp_weights/psychencode/psychencode; \
    rm {params.resdir}/data/fusion_snp_weights/psychencode/PEC_TWAS_weights.tar.gz) > {log} 2>&1"

# Format PsychENCODE SNP-weights
rule format_psychencode:
  input:
    psychencode_data=rules.download_psychENCODE_weights.output,
    weights_pipe=rules.install_snp_weight_pipe.output,
    biomart=rules.download_biomart.output,
    # format_psychENCODE.R re-maps the PsychENCODE weight SNP IDs against the
    # reference .bim (data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr*.bim, R line 51),
    # so its output is reference-derived. This was previously undeclared, so a
    # reference change did not rebuild it (silent staleness). Declaring prep_1kg
    # makes the dependency explicit. NOT ancient() (unlike format_rosmap_smr_data):
    # this rule CAN rebuild from the always-present downloaded weights, so it
    # SHOULD re-run when the reference changes. Caveat: the R script remaps the
    # weights in place and is not re-run idempotent, so a reference-triggered
    # rebuild must start from freshly extracted weights - which holds in the
    # per-epoch resource model (each epoch provisions download->format once).
    reference=rules.prep_1kg.output
  output:
    f"{resdir}/data/format_psychencode.done"
  benchmark:
    f"{resdir}/benchmarks/format_psychencode.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/format_psychencode.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_psychENCODE.R --pipeline_dir {workflow.basedir} --resdir {params.resdir} > {log} 2>&1"

# Download FUSION GTEx v8 EUR SNP-weights
# I am using EUR instead of full sample to avoid LD mismatch
gtex_weights=config["gtex_weights"]

rule download_gtex_weights:
  output:
    touch(f"{resdir}/data/download_fusion_gtex_{{weight}}_weights.done")
  benchmark:
    f"{resdir}/benchmarks/download_gtex_weights_{{weight}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_gtex_weights-{{weight}}.log"
  shell:
    "(mkdir -p {params.resdir}/data/fusion_snp_weights/{wildcards.weight}; wget -O {params.resdir}/data/fusion_snp_weights/GTExv8.EUR.{wildcards.weight}.tar.gz https://s3.us-west-1.amazonaws.com/gtex.v8.fusion/EUR/GTExv8.EUR.{wildcards.weight}.tar.gz; tar xf {params.resdir}/data/fusion_snp_weights/GTExv8.EUR.{wildcards.weight}.tar.gz -C {params.resdir}/data/fusion_snp_weights/{wildcards.weight}; rm {params.resdir}/data/fusion_snp_weights/GTExv8.EUR.{wildcards.weight}.tar.gz; mv {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/GTExv8.EUR.{wildcards.weight}.pos {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}.pos; mv {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/GTExv8.EUR.{wildcards.weight} {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}) > {log} 2>&1"

# Update GTEx v8 P0 and P1 to build GRCh 37
rule update_gtex_coord:
  input:
    f"{resdir}/data/download_fusion_gtex_{{weight}}_weights.done",
    rules.download_biomart.output
  output:
    touch(f"{resdir}/data/update_gtex_coord_{{weight}}.done")
  benchmark:
    f"{resdir}/benchmarks/update_gtex_coord_{{weight}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/update_gtex_coord-{{weight}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/update_gtex_coord.R --pipeline_dir {workflow.basedir} \
      --panel {wildcards.weight} --resdir {params.resdir} > {log} 2>&1"

rule update_gtex_coord_all_panel:
    input: expand(f"{resdir}/data/update_gtex_coord_{{weight}}.done", weight=gtex_weights)

# Download FUSION non-GTEx SNP-weights
non_gtex_weights=config["non_gtex_weights"]

rule download_non_gtex_weights:
  output:
    touch(f"{resdir}/data/download_non_gtex_{{weight}}_weights.done")
  benchmark:
    f"{resdir}/benchmarks/download_non_gtex_weights_{{weight}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_non_gtex_weights-{{weight}}.log"
  shell:
    "(mkdir -p {params.resdir}/data/fusion_snp_weights/{wildcards.weight}; wget --no-check-certificate -O {params.resdir}/data/fusion_snp_weights/{wildcards.weight}.tar.bz2 https://data.broadinstitute.org/alkesgroup/FUSION/WGT/{wildcards.weight}.tar.bz2; tar xvjf {params.resdir}/data/fusion_snp_weights/{wildcards.weight}.tar.bz2 -C {params.resdir}/data/fusion_snp_weights/{wildcards.weight}; rm {params.resdir}/data/fusion_snp_weights/{wildcards.weight}.tar.bz2) > {log} 2>&1"

# Insert N into non-GTEX SNP-weights
rule insert_n_nongtex:
  input:
    f"{resdir}/data/download_non_gtex_{{weight}}_weights.done",
    rules.download_biomart.output
  output:
    touch(f"{resdir}/data/insert_n_nongtex_{{weight}}.done")
  benchmark:
    f"{resdir}/benchmarks/insert_n_nongtex_{{weight}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/insert_n_nongtex-{{weight}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/insert_n_nongtex.R --pipeline_dir {workflow.basedir} \
      --panel {wildcards.weight} --resdir {params.resdir} > {log} 2>&1"

rule insert_n_nongtex_all_panel:
    input: expand(f"{resdir}/data/insert_n_nongtex_{{weight}}.done", weight=non_gtex_weights)

# --- Contributed first-class FUSION panels (figshare, CC BY 4.0) --------------
# Unlike download_non_gtex_weights (Broad mirror, no checksum), these pin the
# figshare download URL + md5 and verify before use. Each rule downloads,
# verifies, extracts, and runs a panel-specific prep script that writes the
# canonical <panel>.pos (PANEL WGT ID CHR P0 P1 N) read by run_twas.

# Fetal-brain gene-level (Bray & Pain 2020, figshare 11637036; 12-19 PCW, N=120).
FETAL_BRAIN_URL = "https://ndownloader.figshare.com/files/22178265"
FETAL_BRAIN_MD5 = "e16e9de8f10be07eadd5c3f20479868a"
rule prep_fetal_brain_weights:
  output:
    f"{resdir}/data/fusion_snp_weights/FETAL.BRAIN.RNASEQ/FETAL.BRAIN.RNASEQ.pos"
  benchmark:
    f"{resdir}/benchmarks/prep_fetal_brain_weights.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir, url=FETAL_BRAIN_URL, md5=FETAL_BRAIN_MD5,
    d=f"{resdir}/data/fusion_snp_weights/FETAL.BRAIN.RNASEQ"
  log:
    f"{resdir}/logs/prep_fetal_brain_weights.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.d}; t={params.d}/dl.tar.gz; "
    "curl -fsSL '{params.url}' -o $t; echo '{params.md5}  '$t | md5sum -c -; "
    "tar xzf $t -C {params.d}; rm -f $t; "
    "Rscript --vanilla {workflow.basedir}/scripts/prep_fetal_brain.R "
    "--panel_dir {params.d} --panel FETAL.BRAIN.RNASEQ --n 120) > {log} 2>&1"

# HERV retrotranscriptome (Duarte, Pain et al. 2024, figshare 22179655; EUR
# N=563). FUSION_weights_EUR_all_1.tar.gz; HERV features only (decision D2).
HERV_URL = "https://ndownloader.figshare.com/files/44227592"
HERV_MD5 = "e5d1c3135a8a56d9ceb3a1ad2558810c"
rule prep_herv_weights:
  output:
    f"{resdir}/data/fusion_snp_weights/CMC.BRAIN.HERV/CMC.BRAIN.HERV.pos"
  benchmark:
    f"{resdir}/benchmarks/prep_herv_weights.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir, url=HERV_URL, md5=HERV_MD5,
    d=f"{resdir}/data/fusion_snp_weights/CMC.BRAIN.HERV"
  log:
    f"{resdir}/logs/prep_herv_weights.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.d}; t={params.d}/dl.tar.gz; "
    "curl -fsSL '{params.url}' -o $t; echo '{params.md5}  '$t | md5sum -c -; "
    "tar xzf $t -C {params.d}; rm -f $t; "
    "Rscript --vanilla {workflow.basedir}/scripts/prep_herv.R "
    "--panel_dir {params.d} --panel CMC.BRAIN.HERV --n 563) > {log} 2>&1"

# Download glist file
rule download_glist:
  output:
    f"{resdir}/data/glist-hg19"
  benchmark:
    f"{resdir}/benchmarks/download_glist.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_glist.log"
  shell:
    "wget -P {params.resdir}/data/ https://www.cog-genomics.org/static/bin/plink/glist-hg19 > {log} 2>&1"

####
# Download TWAS-GSEA
####

rule install_twas_gsea:
  output:
    directory(f"{resdir}/software/TWAS-GSEA/")
  benchmark:
    f"{resdir}/benchmarks/install_twas_gsea.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_twas_gsea.log"
  shell:
    "(git clone https://github.com/opain/TWAS-GSEA.git {output}; \
    cd {output}; \
    git checkout optimisation; \
    git reset --hard 154f4688fb613bdc95d00c01c2723b657de2cfdc) > {log} 2>&1"

####
# Download FeaturePred
####

rule install_feature_pred:
  output:
    directory(f"{resdir}/software/Predicting-TWAS-features/")
  benchmark:
    f"{resdir}/benchmarks/install_feature_pred.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_feature_pred.log"
  shell:
    "(git clone https://github.com/opain/Predicting-TWAS-features.git {output}; \
    cd {output}; \
    git reset --hard b9defcf3c96145ab86f605629c48e0d29daebe0c) > {log} 2>&1"

####
# Download pigz
####

rule install_pigz:
  output:
    f"{resdir}/software/pigz/pigz/pigz"
  benchmark:
    f"{resdir}/benchmarks/install_pigz.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/install_pigz.log"
  shell:
    "(wget -O {params.resdir}/software/pigz.tar.gz https://zlib.net/pigz/pigz.tar.gz; mkdir -p {params.resdir}/software/pigz; tar xvzf {params.resdir}/software/pigz.tar.gz -C {params.resdir}/software/pigz; rm {params.resdir}/software/pigz.tar.gz; cd {params.resdir}/software/pigz/pigz; make) > {log} 2>&1"

####
# Format the external SNP-weights for TWAS
####

if config["external_weights"] == "T":
  external_weights_list=config["external_weights_pos_path"]
  import os.path
  external_weights_path_list=[os.path.dirname(x) for x in external_weights_list]
  external_weights_id_list=[os.path.basename(x) for x in external_weights_list]
  external_weights_id_list=[re.sub(".pos", "", x) for x in external_weights_id_list]

  import os
  for x in list(range(0, len(external_weights_path_list))):
    if not os.path.isdir("".join([resdir, "/data/fusion_snp_weights/",external_weights_id_list[x]])):
      os.system("".join(["mkdir ", resdir, "/data/fusion_snp_weights/",external_weights_id_list[x]]))
      os.system("".join(["cp -r ",external_weights_path_list[x],"/* ", resdir, "/data/fusion_snp_weights/", external_weights_id_list[x],"/"]))

####
# Predict features into 1kg sample
####

# Make complete list of panels without Splicing
weights=gtex_weights + non_gtex_weights
if config["twas_panel_psychencode"] == "T":
  weights.append("psychencode")

# First-class contributed panels (figshare, pinned+checksummed downloads).
if config["twas_panel_fetal_brain"] == "T":
  weights.append("FETAL.BRAIN.RNASEQ")
if config["twas_panel_herv"] == "T":
  weights.append("CMC.BRAIN.HERV")

# Framework-ingested TWAS panels (registry `ingest` block): appended when their
# declared config_flag is set. Nothing panel-specific is hard-coded here.
for _e in _panel_registry.panels_for_analysis(PANEL_REGISTRY, 'TWAS'):
  _ing = _e.get('ingest')
  if _ing and config.get(_ing['config_flag']) == "T":
    weights.append(_e['id'])

if config["external_weights"] == "T":
  weights=weights + external_weights_id_list

# weights_nosplice = the gene-level panels eligible for gene-based downstream
# (combine per-panel outputs, TWAS-GSEA, DrugTargetor). Exclude every TWAS panel
# the registry marks gene_based_downstream: false - currently the CMC splicing
# panel (no gene-level interpretation) and the HERV panel (features are HERVs, not
# genes); both still run TWAS and are packaged, but never feed the gene-set/drug
# steps or the pooled gene FDR. External panels (not in the registry) are treated
# as gene-level and kept.
weights_nosplice=[w for w in weights if w not in REGISTRY_NON_GENE_TWAS]

def feature_pred_input(wildcards):
    inputs = [
        f"{resdir}/software/Predicting-TWAS-features/",
        f"{resdir}/software/pigz/pigz/pigz",
        # Reference-derived: FeaturePred predicts expression into the EUR subset of
        # the reference (shell --PLINK_prefix_chr/--ref_ld_chr/--ref_maf all use
        # 1KG.Phase3.EUR.MAF_001.chr*), so declare prep_1kg - a reference change
        # must rebuild the predicted-expression panels. Declared, NOT ancient()
        # (this is rebuildable), same rationale as format_psychencode.
        f"{resdir}/data/1kg_hgdp/prep_1kg.done",
    ]
    w = wildcards.weight
    if w == "psychencode":
        inputs.append(f"{resdir}/data/format_psychencode.done")
    elif w == "FETAL.BRAIN.RNASEQ":
        inputs.append(f"{resdir}/data/fusion_snp_weights/FETAL.BRAIN.RNASEQ/FETAL.BRAIN.RNASEQ.pos")
    elif w == "CMC.BRAIN.HERV":
        inputs.append(f"{resdir}/data/fusion_snp_weights/CMC.BRAIN.HERV/CMC.BRAIN.HERV.pos")
    elif w in REGISTRY_FUSION_ADAPTER_IDS:
        # Framework-ingested FUSION panel (rules/panel_ingest.smk writes the .pos).
        inputs.append(f"{resdir}/data/fusion_snp_weights/{w}/{w}.pos")
    elif w in gtex_weights:
        inputs.append(f"{resdir}/data/update_gtex_coord_{w}.done")
    elif w in non_gtex_weights:
        inputs.append(f"{resdir}/data/insert_n_nongtex_{w}.done")
    return inputs

# Modify panel column in .pos file
rule feature_pred:
  resources:
    mem_mb=50000,
    cpus=5,
    # feature_pred predicts expression gene-by-gene into the 1KG reference; for
    # the largest panels (Whole_Blood, Thyroid, Lung, Nerve_Tibial, ...) this
    # exceeds the profile's 480-min default and the job is SLURM-killed with
    # TIMEOUT. The profile's auto-derived per-rule runtimes never covered
    # feature_pred, so set a generous one here (36h; well under neurohack_cpu's
    # 90-day cap and cpu's 2-day cap).
    runtime=2160
  input:
    feature_pred_input
  output:
    f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/Reference_Expression_{{weight}}.txt.gz"
  benchmark:
    f"{resdir}/benchmarks/feature_pred_{{weight}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/feature_pred-{{weight}}.log"
  shell:
    "Rscript --vanilla {params.resdir}/software/Predicting-TWAS-features/FeaturePred.V2.0.R \
    	--PLINK_prefix_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr \
    	--weights {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}.pos \
    	--weights_dir {params.resdir}/data/fusion_snp_weights/{wildcards.weight} \
    	--ref_ld_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr \
    	--targ_pred F \
    	--save_ref_expr T \
    	--save_score F \
    	--plink plink \
    	--ref_maf {params.resdir}/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr \
    	--pigz {params.resdir}/software/pigz/pigz/pigz \
    	--memory 40000 \
      --n_cores 5 \
    	--output {params.resdir}/data/predicted_expression/{wildcards.weight} > {log} 2>&1"

# Format expression data for TWAS-GSEA (i.e. remove PANEL from column names)
rule format_pred:
  input:
    f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/Reference_Expression_{{weight}}.txt.gz"
  output:
    touch(f"{resdir}/data/predicted_expression/format_pred_{{weight}}.done")
  benchmark:
    f"{resdir}/benchmarks/format_pred_{{weight}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/format_pred-{{weight}}.log"
  shell:
    "(zcat {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/Reference_Expression_{wildcards.weight}.txt.gz | sed -e s/{wildcards.weight}.//g | gzip > {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/Reference_Expression_{wildcards.weight}_mod.txt.gz; mv {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/Reference_Expression_{wildcards.weight}_mod.txt.gz {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/Reference_Expression_{wildcards.weight}.txt.gz) > {log} 2>&1"

####
# Install lme4qtl
####
# Note the version of conda was not working in R 4.0.2

rule install_lme4qtl:
  input:
    f"{workflow.basedir}/envs/main.yaml"
  output:
    touch(f"{resdir}/software/install_lme4qtl.{LME4QTL_SHA}.done")
  params:
    sha=LME4QTL_SHA
  benchmark:
    f"{resdir}/benchmarks/install_lme4qtl.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_lme4qtl.log"
  shell:
    "Rscript --vanilla -e 'devtools::install_github(\"variani/lme4qtl@{params.sha}\", upgrade = \"never\")' > {log} 2>&1"

####
# Format ROSMAP and Banner PWAS data
####

rule format_pwas_data:
  output:
    f"{resdir}/data/banner_twas/Banner.n152.fusion.WEIGHTS/train_weights_withN.pos"
  benchmark:
    f"{resdir}/benchmarks/format_pwas_data.tsv"
  conda:
    "../envs/main.yaml"
  params:
    # Raw FUSION weight sources: config override if set, else the in-tree staged
    # copies (resolved via resdir). format_pwas_data.R only unzips + inserts N
    # (no reference use), so these are reference-independent.
    rosmap_fusion= config["rosmap_fusion"] if str(config.get("rosmap_fusion", "NA")) not in ("NA", "None", "") else f"{resdir}/data/ROSMAP-PWAS/ROSMAP.n376.fusion.WEIGHTS.zip",
    banner_fusion= config["banner_fusion"] if str(config.get("banner_fusion", "NA")) not in ("NA", "None", "") else f"{resdir}/data/Banner-PWAS/Banner.n152.fusion.WEIGHTS.zip",
    resdir=resdir
  log:
    f"{resdir}/logs/format_pwas_data.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_pwas_data.R --pipeline_dir {workflow.basedir} \
      --rosmap {params.rosmap_fusion} \
      --banner {params.banner_fusion} --resdir {params.resdir} > {log} 2>&1"

# Format drugtargetor database for TWAS-GSEA
rule format_drug_targetor_for_twas_gsea:
  input:
    rules.download_drug_targetor.output,
    rules.download_magma_gene_loc.output
  output:
    f"{resdir}/data/drug_targetor/wholedatabase_for_targetor_directional.prop"
  benchmark:
    f"{resdir}/benchmarks/format_drug_targetor_for_twas_gsea.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/format_drug_targetor_for_twas_gsea.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_drug_targetor_for_twas_gsea.R --pipeline_dir {workflow.basedir} --resdir {params.resdir} > {log} 2>&1"

####
# Download SMR
####

# SMR v1.3.0 (build 2022-04-27). The westlake URL serves the current release with no
# version or checksum, so the extracted binary's sha256 is pinned (verified with -c) to
# catch a silent upstream change and guarantee the version per run. Bump both the version
# comment and the hash together if SMR is deliberately updated.
SMR_SHA256 = "1f6abbc2c078c726a60d06045ce1f60bebb02927f6bc9cc0c2b2706cbb170966"

rule download_smr:
  output:
    f"{resdir}/software/smr/smr_linux_x86_64"
  benchmark:
    f"{resdir}/benchmarks/download_smr.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    sha256=SMR_SHA256
  log:
    f"{resdir}/logs/download_smr.log"
  shell:
    "(rm -rf {params.resdir}/software/smr; \
    mkdir -p {params.resdir}/software/smr; \
    wget -O {params.resdir}/software/smr/smr_Linux.zip https://yanglab.westlake.edu.cn/software/smr/download/smr_Linux.zip; \
    unzip {params.resdir}/software/smr/smr_Linux.zip -d {params.resdir}/software/smr; \
    rm {params.resdir}/software/smr/smr_Linux.zip; \
    chmod +x {params.resdir}/software/smr/smr_linux_x86_64; \
    {params.resdir}/software/smr/smr_linux_x86_64 --version 2>&1 | grep -m1 -i version || true; \
    echo '{params.sha256}  {params.resdir}/software/smr/smr_linux_x86_64' | sha256sum -c -) > {log} 2>&1"

####
# Credible-set coding annotation resources (Phase: credset_coding_annot)
####
# AlphaMissense hg19 precomputed missense scores (CC BY 4.0; Zenodo record
# 10813168). Distributed as plain gzip, so re-bgzip and tabix-index for lookups
# (the hg19 table is chr-prefixed; the annotation script strips 'chr' to join).
AM_HG19_URL = "https://zenodo.org/records/10813168/files/AlphaMissense_hg19.tsv.gz?download=1"

rule download_alphamissense:
  output:
    f"{resdir}/data/alphamissense/AlphaMissense_hg19.bgz",
    f"{resdir}/data/alphamissense/AlphaMissense_hg19.bgz.tbi"
  benchmark:
    f"{resdir}/benchmarks/download_alphamissense.tsv"
  conda:
    "../envs/coding_annot.yaml"
  params:
    url=AM_HG19_URL, d=f"{resdir}/data/alphamissense"
  log:
    f"{resdir}/logs/download_alphamissense.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.d}; "
    "curl -fsSL '{params.url}' -o {params.d}/AlphaMissense_hg19.tsv.gz; "
    "zcat {params.d}/AlphaMissense_hg19.tsv.gz | bgzip > {params.d}/AlphaMissense_hg19.bgz; "
    "tabix -s 1 -b 2 -e 2 -S 1 {params.d}/AlphaMissense_hg19.bgz; "
    "rm -f {params.d}/AlphaMissense_hg19.tsv.gz) > {log} 2>&1"

# Ensembl GRCh37 GFF3 (gene set frozen at release 87) + primary-assembly FASTA
# for bcftools csq. FASTA is faidx-indexed; both use unprefixed contigs ('1'),
# matching the 1000G reference / credible-set coordinates.
CSQ_GFF3_URL  = "https://ftp.ensembl.org/pub/grch37/release-116/gff3/homo_sapiens/Homo_sapiens.GRCh37.87.gff3.gz"
CSQ_FASTA_URL = "https://ftp.ensembl.org/pub/grch37/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz"

rule download_csq_ref:
  output:
    gff3=f"{resdir}/data/csq/Homo_sapiens.GRCh37.87.gff3.gz",
    fasta=f"{resdir}/data/csq/Homo_sapiens.GRCh37.dna.primary_assembly.fa",
    fai=f"{resdir}/data/csq/Homo_sapiens.GRCh37.dna.primary_assembly.fa.fai"
  benchmark:
    f"{resdir}/benchmarks/download_csq_ref.tsv"
  conda:
    "../envs/coding_annot.yaml"
  params:
    gff=CSQ_GFF3_URL, fa=CSQ_FASTA_URL, d=f"{resdir}/data/csq"
  log:
    f"{resdir}/logs/download_csq_ref.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.d}; "
    "curl -fsSL '{params.gff}' -o {params.d}/Homo_sapiens.GRCh37.87.gff3.gz; "
    "curl -fsSL '{params.fa}' -o {params.d}/fa.gz; "
    "gunzip -c {params.d}/fa.gz > {params.d}/Homo_sapiens.GRCh37.dna.primary_assembly.fa; "
    "rm -f {params.d}/fa.gz; "
    "samtools faidx {params.d}/Homo_sapiens.GRCh37.dna.primary_assembly.fa) > {log} 2>&1"

####
# PoPS resources (Phase: pops)
####
# PoPS runs as cloned scripts + a published, Ensembl-gene-ID-keyed feature matrix.
# Clone the repo (ships gene_annot_jun10.txt [ENSGID/GRCh37, 18,384 genes],
# features_jul17_control.txt, and the scripts) and MIRROR the ~7 GB feature matrix
# locally (the upstream Dropbox host is historically flaky - issue #18).
POPS_REPO_URL = "https://github.com/FinucaneLab/pops.git"
# Pin the clone to a specific commit for reproducibility (upstream ships no tags,
# so an unpinned `git clone` would silently drift). This SHA is what the write-up
# generator records as the PoPS version (writeup/registry.yaml).
POPS_COMMIT = "76eb86cba10254490003c8f4dc7ff5ce492d3667"
POPS_FEATURES_URL = "https://www.dropbox.com/scl/fo/ne7xhxkt4dwhvd52a59ub/AFKkJu7ACaun1uuE99kmTkc/data/PoPS.features.txt.gz?rlkey=ltdbcld1enyr1zefg1lfqm61i&dl=1"

rule download_pops:
  output:
    gene_annot=f"{resdir}/software/pops/example/data/utils/gene_annot_jun10.txt",
    control=f"{resdir}/software/pops/example/data/utils/features_jul17_control.txt",
    pops_py=f"{resdir}/software/pops/pops.py",
    munge_py=f"{resdir}/software/pops/munge_feature_directory.py",
    features=f"{resdir}/data/pops/features_raw/PoPS.features.txt.gz"
  benchmark:
    f"{resdir}/benchmarks/download_pops.tsv"
  conda:
    "../envs/main.yaml"
  params:
    repo=POPS_REPO_URL, commit=POPS_COMMIT, feat=POPS_FEATURES_URL, sw=f"{resdir}/software", d=f"{resdir}/data/pops/features_raw"
  log:
    f"{resdir}/logs/download_pops.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.sw} {params.d}; "
    "rm -rf {params.sw}/pops; git clone {params.repo} {params.sw}/pops; "
    "git -C {params.sw}/pops checkout -q {params.commit}; "
    "curl -fsSL '{params.feat}' -o {params.d}/PoPS.features.txt.gz) > {log} 2>&1"

# Dedicated MAGMA gene annotation keyed on Ensembl gene IDs (to match the PoPS
# feature matrix). Built from the PoPS gene_annot_jun10.txt coordinates + the dense
# 1KG+HGDP EUR bim, like NCBI37.3 (magma_annot) but ENSGID instead of Entrez. PoPS
# ships no strand, so a symmetric window is used (pops_magma_window, default 10kb).
rule magma_ensgid_annot:
  input:
    rules.download_magma.output,
    rules.download_pops.output.gene_annot,
    rules.prep_1kg.output
  output:
    annot=f"{resdir}/data/magma/pops_ensgid.genes.annot",
    geneloc=f"{resdir}/data/magma/pops_ensgid.gene.loc"
  benchmark:
    f"{resdir}/benchmarks/magma_ensgid_annot.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir, win=config.get("pops_magma_window", "10")
  log:
    f"{resdir}/logs/magma_ensgid_annot.log"
  shell:
    "(set -eo pipefail; "
    "awk 'NR>1{{print $1\"\\t\"$3\"\\t\"$4\"\\t\"$5\"\\t\"$2}}' "
    "  {params.resdir}/software/pops/example/data/utils/gene_annot_jun10.txt "
    "  > {params.resdir}/data/magma/pops_ensgid.gene.loc; "
    "{params.resdir}/software/magma/magma --annotate window={params.win} "
    "  --snp-loc {params.resdir}/data/magma_ref/1kg_hgdp_EUR.bim "
    "  --gene-loc {params.resdir}/data/magma/pops_ensgid.gene.loc "
    "  --out {params.resdir}/data/magma/pops_ensgid) > {log} 2>&1"

####
# CALDERA resources (Phase: caldera)
####
# CALDERA (Heilbron et al. 2024, MIT) ships its pretrained model + gene locations
# + coding-SNP list in the repo - no retraining. Clone pinned to a commit for
# reproducibility (update deliberately). This SHA is what the write-up generator
# records as the CALDERA version (writeup/registry.yaml).
CALDERA_REPO_URL = "https://github.com/kheilbron/caldera.git"
CALDERA_COMMIT = "81a8a0308741ae986660f711bbf6a7abbd3bca19"

rule download_caldera:
  output:
    model=f"{resdir}/software/caldera/trained_models/caldera_model_no_covs.rds",
    entry=f"{resdir}/software/caldera/z_caldera.R"
  benchmark:
    f"{resdir}/benchmarks/download_caldera.tsv"
  conda:
    "../envs/main.yaml"
  params:
    repo=CALDERA_REPO_URL, commit=CALDERA_COMMIT, sw=f"{resdir}/software"
  log:
    f"{resdir}/logs/download_caldera.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.sw}; "
    "rm -rf {params.sw}/caldera; git clone {params.repo} {params.sw}/caldera; "
    "git -C {params.sw}/caldera checkout -q {params.commit}) > {log} 2>&1"

####
# Format ROSMAP SMR data
####

rule format_rosmap_smr_data:
  input:
    # Reference-derived: format_rosmap_smr_data.R rebuilds the ROSMAP besd and
    # takes allele frequencies from the EUR subset of the reference (ROSMAP is a
    # EUR panel), so the besd MUST be rebuilt when the reference changes - inputs
    # are tracked normally, NOT ancient(). The raw pQTL source is resolved in
    # params (config override, else the in-tree staged copy); see there.
    rules.download_smr.output,
    rules.prep_1kg.output
  output:
    f"{resdir}/data/rosmap_smr/ROSMAP.n376.pQTL.MatrixQTL.txt.besd.epi"
  benchmark:
    f"{resdir}/benchmarks/format_rosmap_smr_data.tsv"
  conda:
    "../envs/main.yaml"
  params:
    # Raw ROSMAP pQTL source: config override if set (e.g. tests/config_test.yaml),
    # else the copy staged in-tree at data/ROSMAP_pQTL/ (resolved via resdir so it
    # follows the per-epoch resource view). NA now falls back to the staged source
    # rather than meaning "unbuildable", so the rule rebuilds instead of failing.
    rosmap_smr= config["rosmap_smr"] if str(config.get("rosmap_smr", "NA")) not in ("NA", "None", "") else f"{resdir}/data/ROSMAP_pQTL/ROSMAP.n376.pQTL.txt",
    resdir=resdir
  log:
    f"{resdir}/logs/format_rosmap_smr_data.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_rosmap_smr_data.R --pipeline_dir {workflow.basedir} \
      --rosmap {params.rosmap_smr} --resdir {params.resdir} > {log} 2>&1"

####
# Download PsychENCODE data for SMR
####

rule download_psychencode_smr:
  output:
    directory(f"{resdir}/data/psychencode_smr/PsychENCODE_cis_eqtl_HCP100_summary/")
  benchmark:
    f"{resdir}/benchmarks/download_psychencode_smr.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_psychencode_smr.log"
  shell:
    "(rm -rf {params.resdir}/data/psychencode_smr; \
    mkdir -p {params.resdir}/data/psychencode_smr; \
    wget --no-check-certificate -O {params.resdir}/data/psychencode_smr/PsychENCODE_cis_eqtl_HCP100_summary.tar.gz http://cnsgenomics.com/data/SMR/PsychENCODE_cis_eqtl_HCP100_summary.tar.gz; \
    tar -xvzf {params.resdir}/data/psychencode_smr/PsychENCODE_cis_eqtl_HCP100_summary.tar.gz -C {params.resdir}/data/psychencode_smr; \
    rm {params.resdir}/data/psychencode_smr/PsychENCODE_cis_eqtl_HCP100_summary.tar.gz) > {log} 2>&1"

##
# Download MetaBrain data in SMR format
##

# Basalganglia
rule download_MetaBrain_Basalganglia:
  output:
    directory(f"{resdir}/data/MetaBrain/Basalganglia")
  benchmark:
    f"{resdir}/benchmarks/download_MetaBrain_Basalganglia.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_MetaBrain_Basalganglia.log"
  shell:
    "(mkdir -p {params.resdir}/data/MetaBrain/Basalganglia; \
    wget -O {params.resdir}/data/MetaBrain/Basalganglia/2020-05-26-Basalganglia-EUR-smr.zip https://download.metabrain.nl/2020-05-26-release/2020-05-26-CisEQTLSummaryStats/2020-05-26-Basalganglia-EUR/2020-05-26-Basalganglia-EUR-smr.zip; \
    unzip -d {params.resdir}/data/MetaBrain/Basalganglia/ {params.resdir}/data/MetaBrain/Basalganglia/2020-05-26-Basalganglia-EUR-smr.zip; \
    rm {params.resdir}/data/MetaBrain/Basalganglia/2020-05-26-Basalganglia-EUR-smr.zip) > {log} 2>&1"

# Cerebellum
rule download_MetaBrain_Cerebellum:
  output:
    directory(f"{resdir}/data/MetaBrain/Cerebellum")
  benchmark:
    f"{resdir}/benchmarks/download_MetaBrain_Cerebellum.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_MetaBrain_Cerebellum.log"
  shell:
    "(mkdir -p {params.resdir}/data/MetaBrain/Cerebellum; \
    wget -O {params.resdir}/data/MetaBrain/Cerebellum/2020-05-26-Cerebellum-EUR-smr.zip https://download.metabrain.nl/2020-05-26-release/2020-05-26-CisEQTLSummaryStats/2020-05-26-Cerebellum-EUR/2020-05-26-Cerebellum-EUR-smr.zip; \
    unzip -d {params.resdir}/data/MetaBrain/Cerebellum/ {params.resdir}/data/MetaBrain/Cerebellum/2020-05-26-Cerebellum-EUR-smr.zip; \
    rm {params.resdir}/data/MetaBrain/Cerebellum/2020-05-26-Cerebellum-EUR-smr.zip) > {log} 2>&1"

# Cortex
rule download_MetaBrain_Cortex:
  output:
    directory(f"{resdir}/data/MetaBrain/Cortex")
  benchmark:
    f"{resdir}/benchmarks/download_MetaBrain_Cortex.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_MetaBrain_Cortex.log"
  shell:
    "(mkdir -p {params.resdir}/data/MetaBrain/Cortex; \
    wget -O {params.resdir}/data/MetaBrain/Cortex/2020-05-26-Cortex-EUR-smr.zip https://download.metabrain.nl/2020-05-26-release/2020-05-26-CisEQTLSummaryStats/2020-05-26-Cortex-EUR/2020-05-26-Cortex-EUR-smr.zip; \
    unzip -d {params.resdir}/data/MetaBrain/Cortex/ {params.resdir}/data/MetaBrain/Cortex/2020-05-26-Cortex-EUR-smr.zip; \
    rm {params.resdir}/data/MetaBrain/Cortex/2020-05-26-Cortex-EUR-smr.zip) > {log} 2>&1"

# Hippocampus
rule download_MetaBrain_Hippocampus:
  output:
    directory(f"{resdir}/data/MetaBrain/Hippocampus")
  benchmark:
    f"{resdir}/benchmarks/download_MetaBrain_Hippocampus.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_MetaBrain_Hippocampus.log"
  shell:
    "(mkdir -p {params.resdir}/data/MetaBrain/Hippocampus; \
    wget -O {params.resdir}/data/MetaBrain/Hippocampus/2020-05-26-Hippocampus-EUR-smr.zip https://download.metabrain.nl/2020-05-26-release/2020-05-26-CisEQTLSummaryStats/2020-05-26-Hippocampus-EUR/2020-05-26-Hippocampus-EUR-smr.zip; \
    unzip -d {params.resdir}/data/MetaBrain/Hippocampus/ {params.resdir}/data/MetaBrain/Hippocampus/2020-05-26-Hippocampus-EUR-smr.zip; \
    rm {params.resdir}/data/MetaBrain/Hippocampus/2020-05-26-Hippocampus-EUR-smr.zip) > {log} 2>&1"

# Spinalcord
rule download_MetaBrain_Spinalcord:
  output:
    directory(f"{resdir}/data/MetaBrain/Spinalcord")
  benchmark:
    f"{resdir}/benchmarks/download_MetaBrain_Spinalcord.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_MetaBrain_Spinalcord.log"
  shell:
    "(mkdir -p {params.resdir}/data/MetaBrain/Spinalcord; \
    wget -O {params.resdir}/data/MetaBrain/Spinalcord/2020-05-26-Spinalcord-EUR-smr.zip https://download.metabrain.nl/2020-05-26-release/2020-05-26-CisEQTLSummaryStats/2020-05-26-Spinalcord-EUR/2020-05-26-Spinalcord-EUR-smr.zip; \
    unzip -d {params.resdir}/data/MetaBrain/Spinalcord/ {params.resdir}/data/MetaBrain/Spinalcord/2020-05-26-Spinalcord-EUR-smr.zip; \
    rm {params.resdir}/data/MetaBrain/Spinalcord/2020-05-26-Spinalcord-EUR-smr.zip) > {log} 2>&1"

rule download_MetaBrain_all:
  input:
    rules.download_MetaBrain_Basalganglia.output,
    rules.download_MetaBrain_Cerebellum.output,
    rules.download_MetaBrain_Cortex.output,
    rules.download_MetaBrain_Hippocampus.output,
    rules.download_MetaBrain_Spinalcord.output
  output:
    touch(f'{resdir}/data/MetaBrain_download.out')

# Update variant IDs in MetaBrain SMR files
rule format_metabrain_esi:
  input:
    f"{resdir}/data/MetaBrain_download.out"
  output:
    touch(f"{resdir}/data/MetaBrain/format_MetaBrain_esi.out")
  benchmark:
    f"{resdir}/benchmarks/format_metabrain_esi.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/format_metabrain_esi.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_metabrain_esi.R --pipeline_dir {workflow.basedir} --resdir {params.resdir} > {log} 2>&1"

# Download eQTLGen data in SMR format
rule download_eqtlgen:
  output:
    touch(f"{resdir}/data/eqtlgen.done")
  benchmark:
    f"{resdir}/benchmarks/download_eqtlgen.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_eqtlgen.log"
  shell:
    "(rm -rf {params.resdir}/data/eqtlgen; \
    mkdir {params.resdir}/data/eqtlgen; \
    wget -O {params.resdir}/data/eqtlgen/cis-eQTL-SMR_20191212.tar.gz https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/SMR_formatted/cis-eQTL-SMR_20191212.tar.gz; \
    tar -xvzf {params.resdir}/data/eqtlgen/cis-eQTL-SMR_20191212.tar.gz -C {params.resdir}/data/eqtlgen/; \
    rm {params.resdir}/data/eqtlgen/cis-eQTL-SMR_20191212.tar.gz; \
    gunzip {params.resdir}/data/eqtlgen/*) > {log} 2>&1"

####
# Download GCSC
####

rule install_gcsc:
  output:
    directory(f"{resdir}/software/GCSC/")
  benchmark:
    f"{resdir}/benchmarks/install_gcsc.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/install_gcsc.log"
  shell:
    "(git clone https://github.com/ksiewert/GCSC.git {output}; \
     cd {output}; \
     git reset --hard b10ea77b9a43399801b46ef70c80516599264123) > {log} 2>&1"

####
# Download GCSC gene co-regulation scores
####

gcsc_tissues=config["gcsc_tissues"]

rule download_gcsc_coreg:
  output:
    f"{resdir}/data/GCSC/coreg/{{gcsc_tissue}}_geneNames.txt"
  benchmark:
    f"{resdir}/benchmarks/download_gcsc_coreg_{{gcsc_tissue}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_gcsc_coreg-{{gcsc_tissue}}.log"
  shell:
    "(wget -O {params.resdir}/data/GCSC/coreg/{wildcards.gcsc_tissue}_coregscores.npz https://storage.googleapis.com/broad-alkesgroup-public/GCSC/Coreg_scores/{wildcards.gcsc_tissue}_coregscores.npz; \
    wget -O {params.resdir}/data/GCSC/coreg/{wildcards.gcsc_tissue}_geneNames.txt https://storage.googleapis.com/broad-alkesgroup-public/GCSC/Coreg_scores/{wildcards.gcsc_tissue}_geneNames.txt) > {log} 2>&1"

rule download_gcsc_coreg_all_tissue:
    input: expand(f"{resdir}/data/GCSC/coreg/{{gcsc_tissue}}_geneNames.txt", gcsc_tissue=gcsc_tissues)

####
# Download corresponding GTEx v7 TWAS weights
####

rule download_gcsc_twas_weights:
  output:
    directory(f"{resdir}/data/GCSC/twas_weights/GTEx.{{gcsc_tissue}}.P01")
  benchmark:
    f"{resdir}/benchmarks/download_gcsc_twas_weights_{{gcsc_tissue}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/download_gcsc_twas_weights-{{gcsc_tissue}}.log"
  shell:
    "(mkdir {params.resdir}/data/GCSC/twas_weights/GTEx.{wildcards.gcsc_tissue}.P01; \
    wget -O {params.resdir}/data/GCSC/twas_weights/GTEx.{wildcards.gcsc_tissue}.P01.tar.bz2 http://gusevlab.org/projects/fusion/weights/GTEx.{wildcards.gcsc_tissue}.P01.tar.bz2; \
    tar xjvf {params.resdir}/data/GCSC/twas_weights/GTEx.{wildcards.gcsc_tissue}.P01.tar.bz2 -C {params.resdir}/data/GCSC/twas_weights/GTEx.{wildcards.gcsc_tissue}.P01; \
    rm {params.resdir}/data/GCSC/twas_weights/GTEx.{wildcards.gcsc_tissue}.P01.tar.bz2) > {log} 2>&1"

rule download_gcsc_twas_weights_all_tissue:
    input: expand(f"{resdir}/data/GCSC/twas_weights/GTEx.{{gcsc_tissue}}.P01", gcsc_tissue=gcsc_tissues)

####
# Pre-compute the gene-gene predicted-expression correlation matrix once per
# weight panel. The result is reused across every (gwas, gene-set) call to
# TWAS-GSEA-fast.R for that panel, so this rule has no {gwas} wildcard.
####

rule build_twas_gsea_cormat:
  resources:
    mem_mb=50000,
    cpus=5
  input:
    rules.install_twas_gsea.output,
    f"{resdir}/data/predicted_expression/format_pred_{{weight}}.done"
  output:
    f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/{{weight}}.CorMat.RDS"
  benchmark:
    f"{resdir}/benchmarks/build_twas_gsea_cormat_{{weight}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    f"{resdir}/logs/build_twas_gsea_cormat-{{weight}}.log"
  shell:
    "Rscript --vanilla {params.resdir}/software/TWAS-GSEA/build_cor_matrix.R \
      --expression_ref {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/Reference_Expression_{wildcards.weight}.txt.gz \
      --pos {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}.pos \
      --min_r2 0.01 \
      --n_cores 5 \
      --output {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/{wildcards.weight} > {log} 2>&1"


####
# Prepare all resources
####

resource_inputs = list()

# Core infrastructure (always needed)
resource_inputs.extend([
    rules.install_liftover.output,
    rules.download_liftover_track.output,
    rules.prep_1kg.output,
    rules.install_genoutils.output,
    rules.download_biomart.output
])

# LDSC
if config["ldsc"] == "T":
    resource_inputs.extend([
        rules.install_ldsc.output,
        rules.download_ldsc_scores.output,
        rules.download_ldsc_hm3.output
    ])

# COJO
if config["cojo"] == "T":
    resource_inputs.append(rules.download_gcta.output)

# Manc-COJO (runs alongside GCTA-COJO; independent flag)
if config["manc_cojo"] == "T":
    resource_inputs.append(rules.download_manc_cojo.output)

# SBayesRC (LD + annotation reference data are shared with GenoPred and not
# downloaded here; only the GCTB binary is staged.)
if config.get("sbayesrc", "F") == "T":
    resource_inputs.append(rules.download_gctb.output)
    resource_inputs.append(rules.download_sbayesrc_annot.output)
    resource_inputs.extend(
        expand(f"{resdir}/data/sbayesrc_ref/{{population}}/ldm.info",
               population=['EUR', 'EAS', 'AFR']))

# sbayesrc_r (SBayesRC R-package route): the SBayesRC package + the baseline2.2
# annotation (shared) + the SBayesRC-author eigen-LD panel. Honour an explicit
# sbayesrc_r_ldref (e.g. GenoPred's staged copy) so reuse doesn't force a download.
if config.get("sbayesrc_r", "F") == "T":
    resource_inputs.append(rules.install_sbayesrc_rpkg.output)
    resource_inputs.append(rules.download_sbayesrc_annot.output)
    _sbrc_r_ld = config.get("sbayesrc_r_ldref", "NA")
    _sbrc_r_ld_base = (f"{resdir}/data/sbayesrc_r_ref"
                       if _sbrc_r_ld in (None, "NA") else _sbrc_r_ld)
    resource_inputs.extend(
        expand(f"{_sbrc_r_ld_base}/{{population}}/ldm.info",
               population=['EUR', 'EAS', 'AFR']))

# SumHer (LDAK): the LDAK binary + the BLD-LDAK HapMap3 tagging files. Honour an
# explicit sumher_ldak / sumher_ref so reuse of an existing copy doesn't force a
# download. Tagging files are keyed by LDAK pop code (gbr/eas/sas/afr).
if config.get("sumher", "F") == "T":
    _sumher_ldak = config.get("sumher_ldak", "NA")
    if _sumher_ldak in (None, "NA"):
        resource_inputs.append(rules.download_ldak.output)
    _sumher_ref = config.get("sumher_ref", "NA")
    _sumher_ref_base = (f"{resdir}/data/sumher_tagging/bld_ldak/hapmap"
                        if _sumher_ref in (None, "NA") else _sumher_ref)
    resource_inputs.extend(
        expand(f"{_sumher_ref_base}/{{ldakpop}}/bld.ldak.hapmap.{{ldakpop}}.tagging",
               ldakpop=['gbr', 'eas', 'sas', 'afr']))

# MAGMA
if config["magma_gene"] == "T" or config["magma_drugtargetor"] == "T" or config["tissue_magma"] == "T" or config.get("brainspan_magma", "F") == "T":
    resource_inputs.append(rules.magma_annot.output)

if config["magma_drugtargetor"] == "T":
    resource_inputs.extend([
        rules.download_atc.output,
        rules.format_drug_targetor.output
    ])

if config["tissue_magma"] == "T":
    resource_inputs.append(rules.prep_tissue_exp.output)

if config.get("brainspan_magma", "F") == "T":
    resource_inputs.append(rules.prep_brainspan_exp.output)

if magma_interaction_enabled:
    resource_inputs.append(rules.prep_tissue_exp.output)

# TWAS
if config["twas_panel_fusion"] == "T" or config["twas_panel_psychencode"] == "T" or config["twas_panel_fetal_brain"] == "T" or config["twas_panel_herv"] == "T" or REGISTRY_TWAS_SELECTED:
    resource_inputs.extend([
        rules.install_fusion.output,
        rules.install_plink2R.output
    ])

if config["twas_panel_psychencode"] == "T":
    resource_inputs.append(rules.format_psychencode.output)

if config["twas_panel_fetal_brain"] == "T":
    resource_inputs.append(rules.prep_fetal_brain_weights.output)

if config["twas_panel_herv"] == "T":
    resource_inputs.append(rules.prep_herv_weights.output)

if config["twas_panel_fusion"] == "T":
    resource_inputs.extend([
        rules.update_gtex_coord_all_panel.input,
        rules.insert_n_nongtex_all_panel.input
    ])

if config["twas_conditional"] == "T":
    resource_inputs.append(rules.download_glist.output)

# TWAS-GSEA
if config["twas_gsea_drugtargetor"] == "T":
    resource_inputs.extend([
        rules.install_twas_gsea.output,
        rules.install_feature_pred.output,
        rules.install_pigz.output,
        rules.install_lme4qtl.output,
        rules.format_drug_targetor_for_twas_gsea.output,
        expand(f"{resdir}/data/predicted_expression/format_pred_{{weight}}.done", weight=weights_nosplice),
        expand(f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/{{weight}}.CorMat.RDS", weight=weights_nosplice),
    ])

# PWAS
if config["pwas_panel_rosmap"] == "T" or config["pwas_panel_banner"] == "T":
    resource_inputs.append(rules.format_pwas_data.output)

# SMR
any_smr = any(config.get(k) == "T" for k in [
    "smr_expression_panel_psychencode",
    "smr_expression_panel_metabrain_basalganglia",
    "smr_expression_panel_metabrain_cerebellum",
    "smr_expression_panel_metabrain_cortex",
    "smr_expression_panel_metabrain_hippocampus",
    "smr_expression_panel_metabrain_spinalcord",
    "smr_expression_panel_eqtlgen",
    "smr_protein_panel_rosmap"
]) or bool(REGISTRY_SMR_SELECTED)

if any_smr:
    resource_inputs.append(rules.download_smr.output)

if config["smr_expression_panel_psychencode"] == "T":
    resource_inputs.append(rules.download_psychencode_smr.output)

any_metabrain = any(config.get(k) == "T" for k in [
    "smr_expression_panel_metabrain_basalganglia",
    "smr_expression_panel_metabrain_cerebellum",
    "smr_expression_panel_metabrain_cortex",
    "smr_expression_panel_metabrain_hippocampus",
    "smr_expression_panel_metabrain_spinalcord"
])

if any_metabrain:
    resource_inputs.append(rules.format_metabrain_esi.output)

if config["smr_expression_panel_eqtlgen"] == "T":
    resource_inputs.append(rules.download_eqtlgen.output)

if config["smr_protein_panel_rosmap"] == "T":
    resource_inputs.append(rules.format_rosmap_smr_data.output)

# Framework-built SMR panels (registry qtl_sumstats_besd): the panel QC report is
# the last step of the build, so it stands for the whole BESD set.
for _id in REGISTRY_SMR_SELECTED:
    resource_inputs.append(f"{resdir}/data/smr_panels/{_id}/{_id}.qc.json")

# GCSC
if config["gcsc"] == "T":
    resource_inputs.extend([
        rules.install_gcsc.output,
        rules.download_gcsc_coreg_all_tissue.input,
        rules.download_gcsc_twas_weights_all_tissue.input
    ])

# Effector-gene / coding-annotation resources.
if config.get("credset_coding_annot", "F") == "T":
    resource_inputs.extend([rules.download_alphamissense.output, rules.download_csq_ref.output])
if config.get("pops", "F") == "T":
    resource_inputs.extend([rules.download_pops.output, rules.magma_ensgid_annot.output])
if config.get("caldera", "F") == "T":
    resource_inputs.append(rules.download_caldera.output)

rule prepare_resources:
  input:
    resource_inputs

