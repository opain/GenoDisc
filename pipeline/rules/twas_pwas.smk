##########
# Analyse GWAS summary statistics
##########

###
# Run TWAS
###

# Per-chromosome memory ceiling for run_twas: FUSION holds the per-chromosome LD
# reference genotype matrix in memory, so peak RSS scales with the number of
# reference SNPs (bigger chr = more memory). Only PsychENCODE now loads the full
# dense 1KG+HGDP panel (~600k-1M SNPs/chr) - every other panel uses the
# HapMap3-restricted reference (~45k SNPs/chr; see _twas_ref_prefix), which needs
# only a few GB. The dense baseline below is ~2x the limits tuned on job
# k1642468_20260729_134415 (the old 1KG-panel limits OOM-killed FUSION on the dense
# panel). Scales with `attempt` so a job that still OOMs is retried with more memory.
def get_run_twas_mem_mb(wildcards, attempt):
    if wildcards.weights in REGISTRY_DENSE:
        base = {
            "1":  30000, "2":  32000, "3":  26000, "4":  26000, "5":  24000,
            "6":  24000, "7":  24000, "8":  22000, "9":  16000, "10": 20000,
            "11": 20000, "12": 20000, "13": 14000, "14": 12000, "15": 12000,
            "16": 12000, "17": 12000, "18": 12000, "19": 10000, "20": 10000,
            "21":  8000, "22":  8000,
        }[str(wildcards.chr)]
    else:
        base = 8000
    return base * attempt

# run twas
# GWAS population (gnomAD super-pop code) -> selects the ancestry-matched LD
# reference. The FUSION weight panels stay EUR-trained, so non-EUR TWAS/PWAS is a
# cross-ancestry approximation (COLOC is suppressed downstream in packaging).
def _pop(w):
    return gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0]

# FUSION LD-reference prefix (--ref_ld_chr). Both references are MAF-filtered per
# population (built by prep_1kg.R) so monomorphic-in-population weight SNPs don't
# break FUSION's LD computation. PsychENCODE weights span SNPs beyond HapMap3, so it
# uses the MAF-filtered dense panel ('.fusion.'); every other panel references only
# HapMap3 SNPs, so it uses the HapMap3-restricted copy ('.hm3.') - result-identical
# but far smaller to load.
def _twas_ref_prefix(w):
    base = "{}/data/1kg_hgdp/1KG.Phase3.{}.MAF_001".format(resdir, _pop(w))
    # PsychENCODE and the HERV panel were trained on a full 1000G reference (not
    # HapMap3-restricted), so they need the dense '.fusion.' reference or ~80% of
    # their weight SNPs would be dropped (verified: hm3 retains ~0.2). Every other
    # panel (incl. the fetal-brain gene panel, which is HapMap3-based) uses '.hm3.'.
    # The dense set comes from the panel registry (ld_density: dense).
    dense = w.weights in REGISTRY_DENSE
    return base + (".fusion.chr" if dense else ".hm3.chr")

rule run_twas:
  resources:
    mem_mb=get_run_twas_mem_mb
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.sumstats.gz",
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.median_N.txt",
    rules.install_fusion.output,
    rules.install_plink2R.output,
    rules.prep_1kg.output,
    rules.format_psychencode.output if config["twas_panel_psychencode"] == "T" else [],
    rules.prep_fetal_brain_weights.output if config["twas_panel_fetal_brain"] == "T" else [],
    rules.prep_herv_weights.output if config["twas_panel_herv"] == "T" else [],
    rules.update_gtex_coord_all_panel.input,
    rules.insert_n_nongtex_all_panel.input,
  output:
    "{outdir}/results/{gwas}/twas/{weights}/{gwas}_twas_{weights}_chr{chr}"
  benchmark:
    "{outdir}/benchmarks/run_twas_{gwas}_{weights}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    ref_prefix=_twas_ref_prefix
  log:
    "{outdir}/logs/run_twas-{gwas}-{weights}-chr{chr}.log"
  shell:
    "(N=$(cat {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.munged.median_N.txt); Rscript --vanilla {params.resdir}/software/fusion/FUSION.assoc_test.R \
    --sumstats {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.munged.sumstats.gz \
    --weights {params.resdir}/data/fusion_snp_weights/{wildcards.weights}/{wildcards.weights}.pos \
    --weights_dir {params.resdir}/data/fusion_snp_weights/{wildcards.weights} \
    --ref_ld_chr {params.ref_prefix} \
    --out {output} \
    --chr {wildcards.chr} \
    --coloc_P 1e-3 \
    --GWASN ${{N}}) > {log} 2>&1"

rule twas_all_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/{weight}/{gwas}_twas_{weight}_chr{chr}", gwas=w.gwas, weight=w.weight, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/twas_{weight}_all_chr.done")

rule twas_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/checks/twas_{weight}_all_chr.done", gwas=w.gwas, weight=weights, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/twas_all_panel.done")

# Combine TWAS results
# Delete conditional results folder to avoid conflicts during reruns
checkpoint combine_twas_res:
  input:
    "{outdir}/results/{gwas}/checks/twas_all_panel.done",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/twas/{gwas}_twas_GW_clean.txt.gz",
    expand("{{outdir}}/results/{{gwas}}/twas/{{gwas}}_twas_{weight}_GW_clean.txt.gz",
           weight=weights_nosplice)
  benchmark:
    "{outdir}/benchmarks/combine_twas_res_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file= config["config_file"]
  log:
    "{outdir}/logs/combine_twas_res-{gwas}.log"
  shell:
    "(Rscript --vanilla {workflow.basedir}/scripts/combine_twas.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file}; \
      rm -rf {outdir}/results/{wildcards.gwas}/twas/conditional) > {log} 2>&1"

# Identify chromosomes with significant associations
from pathlib import Path

def sig_chr_munge(x):
    checkpoint_output = checkpoints.combine_twas_res.get(gwas=x, outdir=outdir).output[0]
    checkpoint_output = outdir + "/results/" + x + "/twas/" + x + "_twas_sig_chr.txt"
    sig_chr_df = pd.read_table(checkpoint_output, sep=' ')
    return sig_chr_df['x'].tolist()

def get_mem_mb_cond(wildcards, attempt):
    return attempt * 50000

# Run conditional analysis
rule run_conditional:
  resources:
    mem_mb=get_mem_mb_cond
  input:
    "{outdir}/results/{gwas}/twas/{gwas}_twas_GW_clean.txt.gz",
    rules.download_glist.output
  output:
    touch("{outdir}/results/{gwas}/checks/run_conditional_{gwas}_{chr}.done")
  benchmark:
    "{outdir}/benchmarks/run_conditional_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop
  log:
    "{outdir}/logs/run_conditional-{gwas}-chr{chr}.log"
  shell:
    "(mkdir -p {outdir}/results/{wildcards.gwas}/twas/conditional; Rscript --vanilla {params.resdir}/software/fusion/FUSION.post_process.R \
      --input {outdir}/results/{wildcards.gwas}/twas/{wildcards.gwas}_twas_GW_clean_sig.txt \
      --sumstats {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.munged.sumstats.gz \
      --report \
      --ref_ld_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.fusion.chr \
      --out {outdir}/results/{wildcards.gwas}/twas/conditional/{wildcards.gwas}_twas_conditional_chr{wildcards.chr} \
      --chr {wildcards.chr} \
      --save_loci \
      --ldsc F \
      --locus_win 500000) > {log} 2>&1"

rule conditional:
    input:
      lambda w: expand("{outdir}/results/{gwas}/checks/run_conditional_{gwas}_{chr}.done", gwas=w.gwas, chr=sig_chr_munge("{}".format(w.gwas)), outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/conditional_all_chr.done")

# Process conditional results
rule process_conditional:
  input:
    "{outdir}/results/{gwas}/checks/conditional_all_chr.done"
  output:
    "{outdir}/results/{gwas}/twas/{gwas}_twas_novelty.csv"
  benchmark:
    "{outdir}/benchmarks/process_conditional_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_conditional-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_conditional.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Run PWAS
###

# Run twas using ROSMAP SNP-weights
rule run_rosmap_pwas:
  resources: mem_mb=lambda wildcards, attempt: 8000 * attempt
  input:
    sumstats="{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.sumstats.gz",
    neff_txt="{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.median_N.txt",
    fusion=rules.install_fusion.output,
    plink2R=rules.install_plink2R.output,
    format_psychencode=rules.format_pwas_data.output,
    prep_1kg=rules.prep_1kg.output
  output:
    "{outdir}/results/{gwas}/pwas/rosmap/{gwas}_pwas_rosmap_chr{chr}"
  benchmark:
    "{outdir}/benchmarks/run_rosmap_pwas_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop
  log:
    "{outdir}/logs/run_rosmap_pwas-{gwas}-chr{chr}.log"
  shell:
    "(N=$(cat {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.munged.median_N.txt); Rscript --vanilla {params.resdir}/software/fusion/FUSION.assoc_test.R \
    --sumstats {input.sumstats} \
    --weights {params.resdir}/data/rosmap_twas/ROSMAP.n376.fusion.WEIGHTS/train_weights_withN.pos \
    --weights_dir {params.resdir}/data/rosmap_twas/ROSMAP.n376.fusion.WEIGHTS \
    --ref_ld_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.hm3.chr \
    --out {output} \
    --chr {wildcards.chr} \
    --coloc_P 5e-2 \
    --GWASN ${{N}}) > {log} 2>&1"

rule rosmap_pwas_all_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/pwas/rosmap/{gwas}_pwas_rosmap_chr{chr}", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/rosmap_pwas_all_chr.done")

# Run twas using Banner SNP-weights
rule run_banner_pwas:
  resources: mem_mb=lambda wildcards, attempt: 8000 * attempt
  input:
    sumstats="{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.sumstats.gz",
    neff_txt="{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.median_N.txt",
    fusion=rules.install_fusion.output,
    plink2R=rules.install_plink2R.output,
    format_psychencode=rules.format_pwas_data.output,
    prep_1kg=rules.prep_1kg.output
  output:
    "{outdir}/results/{gwas}/pwas/banner/{gwas}_pwas_banner_chr{chr}"
  benchmark:
    "{outdir}/benchmarks/run_banner_pwas_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population=_pop
  log:
    "{outdir}/logs/run_banner_pwas-{gwas}-chr{chr}.log"
  shell:
    "(N=$(cat {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.munged.median_N.txt); Rscript --vanilla {params.resdir}/software/fusion/FUSION.assoc_test.R \
    --sumstats {input.sumstats} \
    --weights {params.resdir}/data/banner_twas/Banner.n152.fusion.WEIGHTS/train_weights_withN.pos \
    --weights_dir {params.resdir}/data/banner_twas/Banner.n152.fusion.WEIGHTS \
    --ref_ld_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.hm3.chr \
    --out {output} \
    --chr {wildcards.chr} \
    --coloc_P 5e-2 \
    --GWASN ${{N}}) > {log} 2>&1"

rule banner_pwas_all_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/pwas/banner/{gwas}_pwas_banner_chr{chr}", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/banner_pwas_all_chr.done")

#######
# Run TWAS-GSEA using DrugTargetor sets
#######

# Run TWAS-GSEA-fast.R against the precomputed cor matrix.
rule run_twas_gsea_drug_targetor:
  wildcard_constraints:
    weight="(?!nondir_)(?!atc_).+"
  resources:
    mem_mb=50000,
    cpus=5
  input:
    rules.install_twas_gsea.output,
    "{outdir}/results/{gwas}/twas/{gwas}_twas_{weight}_GW_clean.txt.gz",
    rules.format_drug_targetor_for_twas_gsea.output,
    f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/{{weight}}.CorMat.RDS"
  output:
    touch("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_{weight}.done"),
    # Drug-drug correlation of the per-drug statistics (cov2cor(Z_wh'Z_wh)), a
    # byproduct of this run (no extra TWAS pass), consumed by the drug-level GLS
    # (format_twas_gsea_drug_targetor_gls_results). Requires the engine's
    # --drug_corr_out flag (install_twas_gsea pin must include it).
    corr="{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_{weight}.drugcorr.rds"
  benchmark:
    "{outdir}/benchmarks/run_twas_gsea_drug_targetor_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/run_twas_gsea_drug_targetor-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {params.resdir}/software/TWAS-GSEA/TWAS-GSEA-fast.R \
      --twas_results {outdir}/results/{wildcards.gwas}/twas/{wildcards.gwas}_twas_{wildcards.weight}_GW_clean.txt.gz \
      --pos {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}.pos \
      --input_CorMat {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/{wildcards.weight}.CorMat.RDS \
      --prop_file {params.resdir}/data/drug_targetor/wholedatabase_for_targetor_directional.prop \
      --n_cores 5 \
      --covar GeneLength,NSNP \
      --use_alt_id ID \
      --min_Ngenes 2 \
      --directional T \
      --drug_corr_out {output.corr} \
      --output {outdir}/results/{wildcards.gwas}/twas/drugtargetor/twas_gsea_drugtargetor_{wildcards.weight} > {log} 2>&1"

# Format the output
rule format_twas_gsea_drugtargetor_results:
  wildcard_constraints:
    weight="(?!nondir_).+"
  input:
    "{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_{weight}.done",
    rules.download_atc.output
  output:
    expand("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_{weight}_res_atc_{lv}_res.csv",
           lv=["l2", "l3", "l4"], allow_missing=True)
  benchmark:
    "{outdir}/benchmarks/format_twas_gsea_drugtargetor_results_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_twas_gsea_drugtargetor_results-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_twas_gsea_drugtargetor_results.R --pipeline_dir {workflow.basedir} \
    --twas {wildcards.gwas} \
    --panel {wildcards.weight} \
    --config_file {params.config_file} > {log} 2>&1"

rule format_twas_gsea_drugtargetor_results_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_{weight}_res_atc_{lv}_res.csv", gwas=w.gwas, batch=range(1, 11), lv=["l2", "l3", "l4"], weight=weights_nosplice, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/format_twas_gsea_drugtargetor_results_all_panel.done")

#######
# Run TWAS-GSEA using DrugTargetor sets, non-directional (full .gmt, comparable to MAGMA)
#######

# Non-directional variant of run_twas_gsea_drug_targetor: uses the full .gmt
# (no signed drug effect) and disables --directional so the outcome is
# probit(1 - TWAS.P) instead of signed TWAS.Z. Reuses the same precomputed
# CorMat and TWAS results.
rule run_twas_gsea_drug_targetor_nondirectional:
  resources:
    mem_mb=50000,
    cpus=5
  input:
    rules.install_twas_gsea.output,
    "{outdir}/results/{gwas}/twas/{gwas}_twas_{weight}_GW_clean.txt.gz",
    rules.format_drug_targetor.output,
    f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/{{weight}}.CorMat.RDS"
  output:
    touch("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_nondir_{weight}.done")
  benchmark:
    "{outdir}/benchmarks/run_twas_gsea_drug_targetor_nondirectional_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/run_twas_gsea_drug_targetor_nondirectional-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {params.resdir}/software/TWAS-GSEA/TWAS-GSEA-fast.R \
      --twas_results {outdir}/results/{wildcards.gwas}/twas/{wildcards.gwas}_twas_{wildcards.weight}_GW_clean.txt.gz \
      --pos {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}.pos \
      --input_CorMat {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/{wildcards.weight}.CorMat.RDS \
      --gmt_file {params.resdir}/data/drug_targetor/wholedatabase_for_targetor_symbols.gmt \
      --n_cores 5 \
      --covar GeneLength,NSNP \
      --use_alt_id ID \
      --min_Ngenes 2 \
      --directional F \
      --output {outdir}/results/{wildcards.gwas}/twas/drugtargetor/twas_gsea_drugtargetor_nondir_{wildcards.weight} > {log} 2>&1"

# Format the non-directional output (parallel to format_twas_gsea_drugtargetor_results)
rule format_twas_gsea_drugtargetor_nondirectional_results:
  input:
    "{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_nondir_{weight}.done",
    rules.download_atc.output
  output:
    expand("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_nondir_{weight}_res_atc_{lv}_res.csv",
           lv=["l2", "l3", "l4"], allow_missing=True)
  benchmark:
    "{outdir}/benchmarks/format_twas_gsea_drugtargetor_nondirectional_results_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_twas_gsea_drugtargetor_nondirectional_results-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_twas_gsea_drugtargetor_results.R --pipeline_dir {workflow.basedir} \
    --twas {wildcards.gwas} \
    --panel {wildcards.weight} \
    --mode nondirectional \
    --config_file {params.config_file} > {log} 2>&1"

rule format_twas_gsea_drugtargetor_nondirectional_results_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_nondir_{weight}_res_atc_{lv}_res.csv", gwas=w.gwas, lv=["l2", "l3", "l4"], weight=weights_nosplice, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/format_twas_gsea_drugtargetor_nondirectional_results_all_panel.done")

# Per-gene evidence behind the drug/ATC enrichments (membership x TWAS Z x provenance),
# for the Shiny drill-down. Gated (via report.smk) by twas_gsea_drugtargetor.
rule run_drug_targetor_gene_evidence:
  wildcard_constraints:
    weight="(?!nondir_)(?!atc_).+"
  resources:
    mem_mb=8000,
    cpus=1
  input:
    "{outdir}/results/{gwas}/twas/{gwas}_twas_{weight}_GW_clean.txt.gz",
    rules.download_drug_targetor.output,
    rules.download_magma_gene_loc.output
  output:
    "{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_evidence_{weight}.rds"
  benchmark:
    "{outdir}/benchmarks/run_drug_targetor_gene_evidence_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/run_drug_targetor_gene_evidence-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/drug_targetor_gene_evidence.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --panel {wildcards.weight} \
      --resdir {params.resdir} \
      --outdir {outdir} > {log} 2>&1"

rule drug_targetor_gene_evidence_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_evidence_{weight}.rds", gwas=w.gwas, weight=weights_nosplice, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/drug_targetor_gene_evidence_all_panel.done")

# Drug-level GLS ATC enrichment (DRUGSETS-style): a valid, directional, drug-level
# test (same question as the legacy Wilcoxon). Uses the per-drug T + the drug-drug
# correlation dumped by run_twas_gsea_drug_targetor (.drugcorr.rds; no extra TWAS
# pass). Gated (via report.smk) by drug_targetor_atc_gls. One run emits all levels.
rule format_twas_gsea_drug_targetor_gls_results:
  wildcard_constraints:
    weight="(?!nondir_)(?!atc_).+"
  input:
    "{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_{weight}.drugcorr.rds",
    "{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_{weight}_res_atc_l3_res.csv",
    rules.download_atc.output
  output:
    l2="{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_gls_l2_{weight}_res.csv",
    l3="{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_gls_l3_{weight}_res.csv",
    l4="{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_gls_l4_{weight}_res.csv"
  benchmark:
    "{outdir}/benchmarks/format_twas_gsea_drug_targetor_gls_results_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_twas_gsea_drug_targetor_gls_results-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_twas_gsea_drugtargetor_gls_results.R --pipeline_dir {workflow.basedir} \
    --twas {wildcards.gwas} \
    --panel {wildcards.weight} \
    --config_file {params.config_file} > {log} 2>&1"

rule format_twas_gsea_drug_targetor_gls_results_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_gls_{level}_{weight}_res.csv", gwas=w.gwas, level=["l2","l3","l4"], weight=weights_nosplice, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/format_twas_gsea_drug_targetor_gls_results_all_panel.done")

# VIF-OLS ATC enrichment (CAMERA-style; the recommended drug-level test). Same inputs as
# the GLS above (drugcorr.rds + per-drug clean stats), gated by the same drug_targetor_atc_gls flag.
rule format_twas_gsea_drug_targetor_vif_results:
  wildcard_constraints:
    weight="(?!nondir_)(?!atc_).+"
  input:
    "{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_{weight}.drugcorr.rds",
    "{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_{weight}_res_atc_l3_res.csv",
    rules.download_atc.output
  output:
    l2="{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_vif_l2_{weight}_res.csv",
    l3="{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_vif_l3_{weight}_res.csv",
    l4="{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_vif_l4_{weight}_res.csv"
  benchmark:
    "{outdir}/benchmarks/format_twas_gsea_drug_targetor_vif_results_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_twas_gsea_drug_targetor_vif_results-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_twas_gsea_drugtargetor_vif_results.R --pipeline_dir {workflow.basedir} \
    --twas {wildcards.gwas} \
    --panel {wildcards.weight} \
    --config_file {params.config_file} > {log} 2>&1"

rule format_twas_gsea_drug_targetor_vif_results_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/drugtargetor/twas_gsea_drugtargetor_vif_{level}_{weight}_res.csv", gwas=w.gwas, level=["l2","l3","l4"], weight=weights_nosplice, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/format_twas_gsea_drug_targetor_vif_results_all_panel.done")

# -------------------------------------------------------------------------
# Pathway (MSigDB-style .gmt) TWAS-GSEA — non-directional. Mirrors
# run_twas_gsea_drug_targetor_nondirectional above, iterated over every
# *.gmt in pathway_gmt_dir. User's .gmt files are Entrez-keyed; the
# convert_pathway_gmt rule below produces a symbol-keyed copy under
# {outdir}/results/pathway_gmts/ that TWAS-GSEA can use directly.
# -------------------------------------------------------------------------

rule convert_pathway_gmt:
  # Per-gmt Entrez -> Symbol conversion. Runs once per gmt (no {gwas}
  # wildcard); outputs land under the run outdir, not the user's gmt dir.
  input:
    lambda w: os.path.join(pathway_gmt_dir_val, f"{w.gmt}.gmt")
  output:
    "{outdir}/results/pathway_gmts/{gmt}_symbols.gmt"
  benchmark:
    "{outdir}/benchmarks/convert_pathway_gmt_{gmt}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/convert_pathway_gmt-{gmt}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/convert_gmt_entrez_to_symbol.R \
      {input} {output} {params.resdir}/data/magma/NCBI37.3.gene.loc > {log} 2>&1"

rule twas_gsea_pathway_nondirectional:
  # Each gmt gets its own sub-directory so the (weight, gmt) pair in the
  # filename doesn't force wildcard-splitting on the shared "_" separator
  # (weight values contain underscores, e.g. "Whole_Blood").
  resources:
    mem_mb=50000,
    cpus=5
  input:
    rules.install_twas_gsea.output,
    "{outdir}/results/{gwas}/twas/{gwas}_twas_{weight}_GW_clean.txt.gz",
    "{outdir}/results/pathway_gmts/{gmt}_symbols.gmt",
    f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/{{weight}}.CorMat.RDS"
  output:
    touch("{outdir}/results/{gwas}/twas/pathway/{gmt}/twas_gsea_pathway_nondir_{weight}.done")
  benchmark:
    "{outdir}/benchmarks/twas_gsea_pathway_nondirectional_{gwas}_{weight}_{gmt}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/twas_gsea_pathway_nondirectional-{gwas}-{weight}-{gmt}.log"
  shell:
    "(mkdir -p {outdir}/results/{wildcards.gwas}/twas/pathway/{wildcards.gmt}/; \
     Rscript --vanilla {params.resdir}/software/TWAS-GSEA/TWAS-GSEA-fast.R \
      --twas_results {outdir}/results/{wildcards.gwas}/twas/{wildcards.gwas}_twas_{wildcards.weight}_GW_clean.txt.gz \
      --pos {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}.pos \
      --input_CorMat {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/{wildcards.weight}.CorMat.RDS \
      --gmt_file {outdir}/results/pathway_gmts/{wildcards.gmt}_symbols.gmt \
      --n_cores 5 \
      --covar GeneLength,NSNP \
      --use_alt_id ID \
      --min_Ngenes 5 \
      --directional F \
      --output {outdir}/results/{wildcards.gwas}/twas/pathway/{wildcards.gmt}/twas_gsea_pathway_nondir_{wildcards.weight}) > {log} 2>&1"

rule format_twas_gsea_pathway_results:
  input:
    "{outdir}/results/{gwas}/twas/pathway/{gmt}/twas_gsea_pathway_nondir_{weight}.done"
  output:
    "{outdir}/results/{gwas}/twas/pathway/{gmt}/twas_gsea_pathway_nondir_{weight}.clean.csv"
  benchmark:
    "{outdir}/benchmarks/format_twas_gsea_pathway_results_{gwas}_{weight}_{gmt}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    "{outdir}/logs/format_twas_gsea_pathway_results-{gwas}-{weight}-{gmt}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_twas_gsea_pathway_results.R \
      --competitive {outdir}/results/{wildcards.gwas}/twas/pathway/{wildcards.gmt}/twas_gsea_pathway_nondir_{wildcards.weight}.competitive.txt \
      --out_csv {output} > {log} 2>&1"

rule twas_gsea_pathway_all:
  input:
    lambda w: expand(
      "{outdir}/results/{gwas}/twas/pathway/{gmt}/twas_gsea_pathway_nondir_{weight}.clean.csv",
      outdir=[w.outdir], gwas=[w.gwas], weight=weights_nosplice, gmt=pathway_gmts)
  output:
    touch("{outdir}/results/{gwas}/twas/pathway/twas_gsea_pathway_all.done")

#######
# Run TWAS-GSEA against reprocessed CMAP level5 drug signatures (directional)
#######

# Same shape as run_twas_gsea_drug_targetor, but using a user-supplied prop file
# generated from CMAP level5 (see DrugRepurposing/Code/Published/make_twas_gsea_prop.R).
# The prop file is keyed on HGNC gene symbol to match the ID column produced by
# scripts/combine_twas.R.
rule run_twas_gsea_cmap:
  wildcard_constraints:
    weight="(?!nondir_).+"
  resources:
    mem_mb=100000,
    cpus=8
  input:
    rules.install_twas_gsea.output,
    "{outdir}/results/{gwas}/twas/{gwas}_twas_{weight}_GW_clean.txt.gz",
    f"{resdir}/data/predicted_expression/{{weight}}/Reference_Expression/{{weight}}.CorMat.RDS",
    config["cmap_level5_prop"] if config["twas_gsea_cmap"] == "T" else []
  output:
    touch("{outdir}/results/{gwas}/twas/cmap/twas_gsea_cmap_{weight}.done")
  benchmark:
    "{outdir}/benchmarks/run_twas_gsea_cmap_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    prop=config["cmap_level5_prop"]
  log:
    "{outdir}/logs/run_twas_gsea_cmap-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {params.resdir}/software/TWAS-GSEA/TWAS-GSEA-fast.R \
      --twas_results {outdir}/results/{wildcards.gwas}/twas/{wildcards.gwas}_twas_{wildcards.weight}_GW_clean.txt.gz \
      --pos {params.resdir}/data/fusion_snp_weights/{wildcards.weight}/{wildcards.weight}.pos \
      --input_CorMat {params.resdir}/data/predicted_expression/{wildcards.weight}/Reference_Expression/{wildcards.weight}.CorMat.RDS \
      --prop_file {params.prop} \
      --n_cores 8 \
      --covar GeneLength,NSNP \
      --use_alt_id ID \
      --min_Ngenes 2 \
      --directional T \
      --output {outdir}/results/{wildcards.gwas}/twas/cmap/twas_gsea_cmap_{wildcards.weight} > {log} 2>&1"

rule run_twas_gsea_cmap_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/cmap/twas_gsea_cmap_{weight}.done", gwas=w.gwas, weight=weights_nosplice, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/run_twas_gsea_cmap_all_panel.done")

# Format the per-(gwas, weight) CMAP TWAS-GSEA output: parse signature names,
# attach MOA from compoundinfo_beta.txt, and write per-signature + per-MOA CSVs.
rule format_twas_gsea_cmap_results:
  input:
    "{outdir}/results/{gwas}/twas/cmap/twas_gsea_cmap_{weight}.done"
  output:
    "{outdir}/results/{gwas}/twas/cmap/twas_gsea_cmap_{weight}_drug_res.csv",
    "{outdir}/results/{gwas}/twas/cmap/twas_gsea_cmap_{weight}_moa_res.csv"
  benchmark:
    "{outdir}/benchmarks/format_twas_gsea_cmap_results_{gwas}_{weight}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_twas_gsea_cmap_results-{gwas}-{weight}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_twas_gsea_cmap_results.R --pipeline_dir {workflow.basedir} \
    --twas {wildcards.gwas} \
    --panel {wildcards.weight} \
    --config_file {params.config_file} > {log} 2>&1"

rule format_twas_gsea_cmap_results_all_panel:
    input:
      lambda w: expand("{outdir}/results/{gwas}/twas/cmap/twas_gsea_cmap_{weight}_drug_res.csv", gwas=w.gwas, weight=weights_nosplice, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/format_twas_gsea_cmap_results_all_panel.done")
