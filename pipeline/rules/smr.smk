##########
# Analyse GWAS summary statistics
##########

####
# Format sumstats for SMR
####

rule format_sumstats_smr:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.gz"
  output:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.cojo"
  benchmark:
    "{outdir}/benchmarks/format_sumstats_smr_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_sumstats_smr-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_sumstats_smr.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

####
# Format sumstats for COJO / Manc-COJO. Same format as the SMR input, but from
# .cleaned.finemap.gz, which also holds strand-ambiguous variants whose strand was
# established (SMR keeps the non-ambiguous .cleaned.cojo).
####

rule format_sumstats_cojo:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.finemap.gz"
  output:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.finemap.cojo"
  benchmark:
    "{outdir}/benchmarks/format_sumstats_cojo_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_sumstats_cojo-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_sumstats_smr.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --suffix .finemap \
      --config_file {params.config_file} > {log} 2>&1"

####
# Run SMR using eQTL
####

# GWAS population (gnomAD super-pop code) -> selects the ancestry-matched LD
# reference. The eQTL/pQTL besd panels stay EUR-trained, so non-EUR SMR is a
# cross-ancestry approximation (HEIDI is suppressed downstream in packaging).
def _pop(w):
    return gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0]

def _smr_diff_freq(w):
    # SMR aborts when >5% of SNPs differ by >0.2 in allele frequency between the
    # GWAS, the eQTL panel and the LD reference. For a non-EUR GWAS the EUR-trained
    # eQTL panel differs from the non-EUR GWAS/LD by design, so relax the abort
    # (--diff-freq-prop 1): SMR still drops the discordant SNPs and runs on the
    # rest - the cross-ancestry approximation (HEIDI is suppressed in packaging).
    # EUR keeps SMR's default behaviour (empty -> no flag).
    return '--diff-freq-prop 1' if _pop(w) != 'EUR' else ''

rule run_psychencode_smr:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.cojo",
    rules.download_psychencode_smr.output
  output:
    "{outdir}/results/{gwas}/smr/psychencode/{gwas}_smr_psychencode_chr{chr}.smr"
  benchmark:
    "{outdir}/benchmarks/run_psychencode_smr_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop,
    diff_freq=_smr_diff_freq
  log:
    "{outdir}/logs/run_psychencode_smr-{gwas}-chr{chr}.log"
  shell:
    "{params.resdir}/software/smr/smr_linux_x86_64 \
    --bfile {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr} \
    --gwas-summary {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.cojo \
    --beqtl-summary {params.resdir}/data/psychencode_smr/PsychENCODE_cis_eqtl_HCP100_summary/Gandal_PsychENCODE_eQTL_HCP100+gPCs20_QTLtools \
    {params.diff_freq} \
    --out {outdir}/results/{wildcards.gwas}/smr/psychencode/{wildcards.gwas}_smr_psychencode_chr{wildcards.chr} > {log} 2>&1"

rule run_psychencode_smr_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/psychencode/{gwas}_smr_psychencode_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/psychencode_smr_all_chr.done")

########
# Run SMR with eQTLGen
########

rule run_eqtlgen_smr:
  resources:
    mem_mb=6000
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.cojo",
    rules.download_eqtlgen.output
  output:
    "{outdir}/results/{gwas}/smr/eqtlgen/{gwas}_smr_eqtlgen_chr{chr}.smr"
  benchmark:
    "{outdir}/benchmarks/run_eqtlgen_smr_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop,
    diff_freq=_smr_diff_freq
  log:
    "{outdir}/logs/run_eqtlgen_smr-{gwas}-chr{chr}.log"
  shell:
    "{params.resdir}/software/smr/smr_linux_x86_64 \
    --bfile {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr} \
    --gwas-summary {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.cojo \
    --beqtl-summary {params.resdir}/data/eqtlgen/cis-eQTLs-full_eQTLGen_AF_incl_nr_formatted_20191212.new.txt_besd-dense \
    {params.diff_freq} \
    --out {outdir}/results/{wildcards.gwas}/smr/eqtlgen/{wildcards.gwas}_smr_eqtlgen_chr{wildcards.chr} > {log} 2>&1"

rule run_eqtlgen_smr_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/eqtlgen/{gwas}_smr_eqtlgen_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/eqtlgen_smr_all_chr.done")

# Format SMR eQTLGen results
rule format_eqtlgen_smr:
  input:
    "{outdir}/results/{gwas}/checks/eqtlgen_smr_all_chr.done",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/smr/eqtlgen/{gwas}_smr_eqtlgen_GW.txt.gz"
  benchmark:
    "{outdir}/benchmarks/format_eqtlgen_smr_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_eqtlgen_smr-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_eqtlgen_smr.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

####
# Run SMR using pQTL
####

rule run_rosmap_smr:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.cojo",
    rules.format_rosmap_smr_data.output
  output:
    "{outdir}/results/{gwas}/smr/rosmap/{gwas}_smr_rosmap_chr{chr}.smr"
  benchmark:
    "{outdir}/benchmarks/run_rosmap_smr_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop,
    diff_freq=_smr_diff_freq
  log:
    "{outdir}/logs/run_rosmap_smr-{gwas}-chr{chr}.log"
  shell:
    "{params.resdir}/software/smr/smr_linux_x86_64 \
    --bfile {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr} \
    --gwas-summary {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.cojo \
    --beqtl-summary {params.resdir}/data/rosmap_smr/ROSMAP.n376.pQTL.MatrixQTL.txt.besd \
    {params.diff_freq} \
    --out {outdir}/results/{wildcards.gwas}/smr/rosmap/{wildcards.gwas}_smr_rosmap_chr{wildcards.chr} > {log} 2>&1"

rule run_rosmap_smr_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/rosmap/{gwas}_smr_rosmap_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/rosmap_smr_all_chr.done")

# Format rosmap smr results
rule process_rosmap_smr:
  input:
    "{outdir}/results/{gwas}/checks/rosmap_smr_all_chr.done",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/smr/rosmap/{gwas}_smr_rosmap_GW.txt.gz"
  benchmark:
    "{outdir}/benchmarks/process_rosmap_smr_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_rosmap_smr-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_rosmap_smr.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"


###
# Run SMR with MetaBrain
###

rule smr_analysis_MetaBrain:
  resources:
    mem_mb=15000
  input:
    rules.prep_1kg.output,
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.cojo",
    rules.format_metabrain_esi.output
  output:
    "{outdir}/results/{gwas}/smr/metabrain/{tissue}/{gwas}_smr_metabrain_{tissue}_chr{chr}.smr"
  benchmark:
    "{outdir}/benchmarks/smr_analysis_MetaBrain_{gwas}_{tissue}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop,
    diff_freq=_smr_diff_freq
  log:
    "{outdir}/logs/smr_analysis_MetaBrain-{gwas}-{tissue}-chr{chr}.log"
  shell:
    "{params.resdir}/software/smr/smr_linux_x86_64 \
      --bfile {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr} \
      --gwas-summary {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.cojo \
      --beqtl-summary {params.resdir}/data/MetaBrain/{wildcards.tissue}/2020-05-26-{wildcards.tissue}-EUR-{wildcards.chr}-SMR-besd \
      {params.diff_freq} \
      --out {outdir}/results/{wildcards.gwas}/smr/metabrain/{wildcards.tissue}/{wildcards.gwas}_smr_metabrain_{wildcards.tissue}_chr{wildcards.chr} \
      --thread-num 1 > {log} 2>&1"

rule run_smr_analysis_MetaBrain_Basalganglia:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/metabrain/Basalganglia/{gwas}_smr_metabrain_Basalganglia_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch('{outdir}/results/{gwas}/checks/metabrain_smr_basalganglia_all_chr.done')

rule run_smr_analysis_MetaBrain_Cerebellum:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/metabrain/Cerebellum/{gwas}_smr_metabrain_Cerebellum_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch('{outdir}/results/{gwas}/checks/metabrain_smr_cerebellum_all_chr.done')

rule run_smr_analysis_MetaBrain_Cortex:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/metabrain/Cortex/{gwas}_smr_metabrain_Cortex_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch('{outdir}/results/{gwas}/checks/metabrain_smr_cortex_all_chr.done')

rule run_smr_analysis_MetaBrain_Hippocampus:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/metabrain/Hippocampus/{gwas}_smr_metabrain_Hippocampus_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch('{outdir}/results/{gwas}/checks/metabrain_smr_hippocampus_all_chr.done')

rule run_smr_analysis_MetaBrain_Spinalcord:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/metabrain/Spinalcord/{gwas}_smr_metabrain_Spinalcord_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch('{outdir}/results/{gwas}/checks/metabrain_smr_spinalcord_all_chr.done')

rule run_smr_analysis_MetaBrain_all_tissue:
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/metabrain/{tissue}/{gwas}_smr_metabrain_{tissue}_chr{chr}.smr", gwas=w.gwas, chr=chromosomes, tissue=['Basalganglia','Cerebellum','Cortex','Hippocampus','Spinalcord'], outdir={outdir})
    output:
      touch('{outdir}/results/{gwas}/checks/metabrain_smr_all_tissue_all_chr.done')

# Format MetaBrain SMR results
metabrain_output = list()

if config["smr_expression_panel_metabrain_basalganglia"] == "T":
    metabrain_output.append("{outdir}/results/{gwas}/checks/metabrain_smr_basalganglia_all_chr.done")

if config["smr_expression_panel_metabrain_cerebellum"] == "T":
    metabrain_output.append("{outdir}/results/{gwas}/checks/metabrain_smr_cerebellum_all_chr.done")

if config["smr_expression_panel_metabrain_cortex"] == "T":
    metabrain_output.append("{outdir}/results/{gwas}/checks/metabrain_smr_cortex_all_chr.done")

if config["smr_expression_panel_metabrain_hippocampus"] == "T":
    metabrain_output.append("{outdir}/results/{gwas}/checks/metabrain_smr_hippocampus_all_chr.done")

if config["smr_expression_panel_metabrain_spinalcord"] == "T":
    metabrain_output.append("{outdir}/results/{gwas}/checks/metabrain_smr_spinalcord_all_chr.done")

rule format_metabrain_smr:
  input:
    metabrain_output,
    f"{workflow.basedir}/scripts/format_metabrain_smr.R",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/smr/metabrain/{gwas}_smr_metabrain_GW.txt.gz"
  benchmark:
    "{outdir}/benchmarks/format_metabrain_smr_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_metabrain_smr-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_metabrain_smr.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Run SMR with framework-built panels (registry ingest.adapter qtl_sumstats_besd)
###
# One generic rule for every registry SMR panel built from QTL summary statistics
# (rules/panel_ingest.smk). Selected per run by the entry's config_flag
# (REGISTRY_SMR_SELECTED); packaged by read_smr_exp from the registry.

def _registry_smr_diff_freq(w):
    # As _smr_diff_freq, plus: also relax when the PANEL's ancestry does not match
    # the GWAS population. A matched-ancestry run keeps SMR's default abort (>5% of
    # SNPs with allele-frequency difference > 0.2), but an ancestry-mismatched panel
    # differs from the GWAS/LD reference by design (~20-33% of SNPs for an EUR GWAS
    # vs an AFR/EAS panel), which would otherwise abort SMR. SMR still drops the
    # discordant SNPs; HEIDI is suppressed for mismatched panels in packaging.
    pop = _pop(w)
    panel_anc = PANEL_REGISTRY_BY_ID[w.id]['ancestry']
    relax = pop != 'EUR' or _panel_registry.ancestry_match(pop, panel_anc) != 'match'
    return '--diff-freq-prop 1' if relax else ''

rule run_registry_smr:
  wildcard_constraints:
    id = "|".join(_re.escape(x) for x in REGISTRY_SMR_ADAPTER_IDS) if REGISTRY_SMR_ADAPTER_IDS else r"a^"
  resources:
    mem_mb=8000
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.cojo",
    f"{resdir}/data/smr_panels/{{id}}/{{id}}.qc.json",
    rules.download_smr.output
  output:
    "{outdir}/results/{gwas}/smr/registry/{id}/{gwas}_smr_{id}_chr{chr}.smr"
  benchmark:
    "{outdir}/benchmarks/run_registry_smr_{gwas}_{id}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop,
    diff_freq=_registry_smr_diff_freq
  log:
    "{outdir}/logs/run_registry_smr-{gwas}-{id}-chr{chr}.log"
  shell:
    "{params.resdir}/software/smr/smr_linux_x86_64 \
    --bfile {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr} \
    --gwas-summary {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.cojo \
    --beqtl-summary {params.resdir}/data/smr_panels/{wildcards.id}/{wildcards.id}.chr{wildcards.chr} \
    {params.diff_freq} \
    --out {outdir}/results/{wildcards.gwas}/smr/registry/{wildcards.id}/{wildcards.gwas}_smr_{wildcards.id}_chr{wildcards.chr} \
    --thread-num 1 > {log} 2>&1"

rule run_registry_smr_chr:
    wildcard_constraints:
      id = "|".join(_re.escape(x) for x in REGISTRY_SMR_ADAPTER_IDS) if REGISTRY_SMR_ADAPTER_IDS else r"a^"
    input:
      lambda w: expand("{outdir}/results/{gwas}/smr/registry/{id}/{gwas}_smr_{id}_chr{chr}.smr", gwas=w.gwas, id=w.id, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/registry_smr_{id}_all_chr.done")
