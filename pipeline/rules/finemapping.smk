##################
# Run SuSiE
##################

def get_mem_mb_fine(wildcards, attempt):
    return attempt * 20000

def get_runtime_fine(wildcards, attempt):
    return attempt * 30   # 30 / 60 / 90 min across restart-times

rule finemap:
  resources:
    mem_mb=get_mem_mb_fine,
    runtime=get_runtime_fine
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.finemap.gz",
    "{outdir}/results/{gwas}/clump/{gwas}.GW.clump.clean.csv"
  output:
    "{outdir}/results/{gwas}/checks/{gwas}.chr{chr}.finemap.done"
  benchmark:
    "{outdir}/benchmarks/finemap_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    population= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0],
    config_file=config['config_file']
  log:
    "{outdir}/logs/finemap-{gwas}-chr{chr}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/finemap.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --population {params.population} \
      --config_file {params.config_file} \
      --chr {wildcards.chr} > {log} 2>&1"

rule finemap_all_chr:
    input: 
      lambda w: expand("{outdir}/results/{gwas}/checks/{gwas}.chr{chr}.finemap.done", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output: 
      touch("{outdir}/results/{gwas}/checks/finemap_all_chr.done")

#################
# Process SuSiE results
#################

def get_mem_mb_process_fine(wildcards, attempt):
    return attempt * 16000   # 16 / 32 / 48 GB; the 4GB default OOM'd processing a 963-locus GWAS

rule process_finemap:
  resources:
    mem_mb=get_mem_mb_process_fine
  input:
    "{outdir}/results/{gwas}/checks/finemap_all_chr.done",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/finemap/{gwas}.GW.finemap.L1.csv",
    "{outdir}/results/{gwas}/finemap/{gwas}.GW.finemap.locus_pip.csv",
    "{outdir}/results/{gwas}/finemap/{gwas}.GW.finemap.locus_pip.L1.csv",
    "{outdir}/results/{gwas}/finemap/{gwas}.GW.finemap.ld_to_lead.csv",
    "{outdir}/results/{gwas}/finemap/{gwas}.GW.finemap.recomb.csv"
  benchmark:
    "{outdir}/benchmarks/process_finemap_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_finemap-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_finemap.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

#################
# Per-variant credible-set table (PIP + alleles) for coding annotation / CALDERA
#################
# Reads the saved susie_rss fit objects (per-variant PIP, named by rsID) and joins
# alleles from the cleaned sumstats. Gated so it only runs when a downstream
# consumer (credible-set coding annotation or CALDERA) needs it.

rule extract_credset_variants:
  input:
    "{outdir}/results/{gwas}/checks/finemap_all_chr.done"
  output:
    "{outdir}/results/{gwas}/finemap/{gwas}.GW.credset_variants.csv"
  benchmark:
    "{outdir}/benchmarks/extract_credset_variants_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file'],
    population= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0]
  log:
    "{outdir}/logs/extract_credset_variants-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/extract_credset_variants.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --population {params.population} \
      --config_file {params.config_file} > {log} 2>&1"


















