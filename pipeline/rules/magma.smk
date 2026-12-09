##########
# Analyse GWAS summary statistics
##########

####
# Run MAGMA
####

# MAGMA gene window (kb). The default 35/10 window uses the shared resource
# annotation; any other window gets a per-job annotation (magma_annot_custom).
def _fmt_kb(x):
    x = float(x)
    if x < 0:
        raise ValueError(f"MAGMA gene window must be >= 0 kb (got {x})")
    return f"{x:g}"

MAGMA_WINDOW_UP = _fmt_kb(config.get("magma_window_up", 35))
MAGMA_WINDOW_DOWN = _fmt_kb(config.get("magma_window_down", 10))
if (MAGMA_WINDOW_UP, MAGMA_WINDOW_DOWN) == ("35", "10"):
    MAGMA_GENE_ANNOT = rules.magma_annot.output[0]
else:
    MAGMA_GENE_ANNOT = f"{outdir}/magma_annot/NCBI37.3.w{MAGMA_WINDOW_UP}_{MAGMA_WINDOW_DOWN}.genes.annot"

rule magma_annot_custom:
  input:
    rules.magma_annot.output
  output:
    f"{outdir}/magma_annot/NCBI37.3.w{MAGMA_WINDOW_UP}_{MAGMA_WINDOW_DOWN}.genes.annot"
  benchmark:
    f"{outdir}/benchmarks/magma_annot_custom.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    prefix=f"{outdir}/magma_annot/NCBI37.3.w{MAGMA_WINDOW_UP}_{MAGMA_WINDOW_DOWN}"
  log:
    f"{outdir}/logs/magma_annot_custom.log"
  shell:
    # Same SNP set and gene locations as the shared magma_annot, user window.
    "{params.resdir}/software/magma/magma \
      --annotate window={MAGMA_WINDOW_UP},{MAGMA_WINDOW_DOWN} \
      --snp-loc {params.resdir}/data/magma_ref/1kg_hgdp_EUR.bim \
      --gene-loc {params.resdir}/data/magma/NCBI37.3.gene.loc \
      --out {params.prefix} > {log} 2>&1"

# Run gene level association analysis
rule magma_gene_level:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.incl_ambig.gz",
    annot=MAGMA_GENE_ANNOT
  output:
    "{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw"
  benchmark:
    "{outdir}/benchmarks/magma_gene_level_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    population= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0]
  log:
    "{outdir}/logs/magma_gene_level-{gwas}.log"
  shell:
    "(gzip -f -d -c {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.incl_ambig.gz > {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.magma_gene; \
    {params.resdir}/software/magma/magma \
      --bfile {params.resdir}/data/magma_ref/1kg_hgdp_{params.population} \
      --pval {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.magma_gene use=SNP,P ncol=N \
      --gene-annot {input.annot} \
      --out {outdir}/results/{wildcards.gwas}/magma/magma_gene_level; rm -f {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.magma_gene) > {log} 2>&1"

# Format the MAGMA gene results
rule format_magma_gene_results:
  input:
    "{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw"
  output:
    "{outdir}/results/{gwas}/magma/magma_gene_level.clean.csv"
  benchmark:
    "{outdir}/benchmarks/format_magma_gene_results_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_magma_gene_results-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_magma_gene_results.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

# Run Drug Targetor enrichment analysis
rule magma_drug_targetor:
  input:
    "{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw",
    f"{resdir}/data/drug_targetor/wholedatabase_for_targetor.gmt"
  output:
    "{outdir}/results/{gwas}/magma/magma_drug_targetor.gsa.out"
  benchmark:
    "{outdir}/benchmarks/magma_drug_targetor_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/magma_drug_targetor-{gwas}.log"
  shell:
    "{params.resdir}/software/magma/magma \
      --gene-results {outdir}/results/{wildcards.gwas}/magma/magma_gene_level.genes.raw \
      --set-annot {params.resdir}/data/drug_targetor/wholedatabase_for_targetor.gmt \
      --out {outdir}/results/{wildcards.gwas}/magma/magma_drug_targetor > {log} 2>&1"

# Format the MAGMA GSEA results
rule format_magma_results:
  input:
    "{outdir}/results/{gwas}/magma/magma_drug_targetor.gsa.out",
    rules.download_atc.output
  output:
    expand("{outdir}/results/{gwas}/magma/magma_drug_targetor_atc_{lv}_res.csv",
           lv=["l2", "l3", "l4"], allow_missing=True)
  benchmark:
    "{outdir}/benchmarks/format_magma_results_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/format_magma_results-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_magma_gsea_results.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

# -------------------------------------------------------------------------
# DRUGSETS-style drug-level GLS ATC enrichment on the MAGMA per-drug results.
# Sigma (drug-drug correlation) is reconstructed from the MAGMA gene-gene
# correlations in .genes.raw (compute_magma_drugcorr.R); the GLS regresses the
# per-drug BETA/SE on an ATC-class indicator + size covariates weighted by
# Sigma^-1 (format_magma_drugtargetor_gls_results.R). MAGMA is tissue-
# independent, so there is one result per GWAS (no panel wildcard).
# -------------------------------------------------------------------------

rule compute_magma_drugcorr:
  input:
    raw="{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw",
    gsa="{outdir}/results/{gwas}/magma/magma_drug_targetor.gsa.out",
    gmt=f"{resdir}/data/drug_targetor/wholedatabase_for_targetor.gmt"
  output:
    "{outdir}/results/{gwas}/magma/magma_drug_targetor.drugcorr.rds"
  benchmark:
    "{outdir}/benchmarks/compute_magma_drugcorr_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    "{outdir}/logs/compute_magma_drugcorr-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/compute_magma_drugcorr.R \
      {input.raw} {input.gmt} {input.gsa} {output} > {log} 2>&1"

rule format_magma_drug_targetor_gls_results:
  input:
    gsa="{outdir}/results/{gwas}/magma/magma_drug_targetor.gsa.out",
    corr="{outdir}/results/{gwas}/magma/magma_drug_targetor.drugcorr.rds",
    atc=rules.download_atc.output
  output:
    l2="{outdir}/results/{gwas}/magma/magma_drug_targetor_gls_l2_res.csv",
    l3="{outdir}/results/{gwas}/magma/magma_drug_targetor_gls_l3_res.csv",
    l4="{outdir}/results/{gwas}/magma/magma_drug_targetor_gls_l4_res.csv"
  benchmark:
    "{outdir}/benchmarks/format_magma_drug_targetor_gls_results_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    "{outdir}/logs/format_magma_drug_targetor_gls_results-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_magma_drugtargetor_gls_results.R \
      {input.gsa} {input.corr} {input.atc} {outdir}/results/{wildcards.gwas}/magma > {log} 2>&1"

# VIF-OLS ATC enrichment (CAMERA-style; the recommended drug-level test). Same inputs as
# the GLS above (gsa.out + drugcorr.rds), gated by the same magma_drugtargetor_gls flag.
rule format_magma_drug_targetor_vif_results:
  input:
    gsa="{outdir}/results/{gwas}/magma/magma_drug_targetor.gsa.out",
    corr="{outdir}/results/{gwas}/magma/magma_drug_targetor.drugcorr.rds",
    atc=rules.download_atc.output
  output:
    l2="{outdir}/results/{gwas}/magma/magma_drug_targetor_vif_l2_res.csv",
    l3="{outdir}/results/{gwas}/magma/magma_drug_targetor_vif_l3_res.csv",
    l4="{outdir}/results/{gwas}/magma/magma_drug_targetor_vif_l4_res.csv"
  benchmark:
    "{outdir}/benchmarks/format_magma_drug_targetor_vif_results_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    "{outdir}/logs/format_magma_drug_targetor_vif_results-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_magma_drugtargetor_vif_results.R \
      {input.gsa} {input.corr} {input.atc} {outdir}/results/{wildcards.gwas}/magma > {log} 2>&1"

# -------------------------------------------------------------------------
# Pathway (MSigDB-style .gmt) enrichment — same MAGMA gene-set analysis as
# magma_drug_targetor above, but iterated over every *.gmt in
# pathway_gmt_dir. Enabled with config[magma_pathway] == 'T'; the wildcard
# domain (pathway_gmts) is populated in dependencies.smk at parse time.
# -------------------------------------------------------------------------

rule magma_pathway:
  # Each gmt gets its own sub-directory to avoid ambiguity between the
  # {gmt} wildcard and any downstream {weight} wildcard whose values (e.g.
  # "Whole_Blood") contain the same "_" separator.
  input:
    "{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw",
    lambda w: os.path.join(pathway_gmt_dir_val, f"{w.gmt}.gmt")
  output:
    "{outdir}/results/{gwas}/magma/pathway/{gmt}/magma_pathway.gsa.out"
  benchmark:
    "{outdir}/benchmarks/magma_pathway_{gwas}_{gmt}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    gmt_path=lambda w: os.path.join(pathway_gmt_dir_val, f"{w.gmt}.gmt")
  log:
    "{outdir}/logs/magma_pathway-{gwas}-{gmt}.log"
  shell:
    "(mkdir -p {outdir}/results/{wildcards.gwas}/magma/pathway/{wildcards.gmt}/; \
     {params.resdir}/software/magma/magma \
      --gene-results {outdir}/results/{wildcards.gwas}/magma/magma_gene_level.genes.raw \
      --set-annot {params.gmt_path} \
      --out {outdir}/results/{wildcards.gwas}/magma/pathway/{wildcards.gmt}/magma_pathway) > {log} 2>&1"

rule format_magma_pathway_results:
  input:
    "{outdir}/results/{gwas}/magma/pathway/{gmt}/magma_pathway.gsa.out"
  output:
    "{outdir}/results/{gwas}/magma/pathway/{gmt}/magma_pathway.clean.csv"
  benchmark:
    "{outdir}/benchmarks/format_magma_pathway_results_{gwas}_{gmt}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    "{outdir}/logs/format_magma_pathway_results-{gwas}-{gmt}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/format_magma_pathway_results.R \
      --gsa_out {input} --out_csv {output} > {log} 2>&1"

# Fan-in target used by report.smk so it only needs one dependency per
# primary rather than N per-gmt clean CSVs.
rule magma_pathway_all:
  input:
    lambda w: expand(
      "{outdir}/results/{gwas}/magma/pathway/{gmt}/magma_pathway.clean.csv",
      outdir=[w.outdir], gwas=[w.gwas], gmt=pathway_gmts)
  output:
    touch("{outdir}/results/{gwas}/magma/pathway/magma_pathway_all.done")

# Compare TWAS signiture compared to enriched drugs in MAGMA
rule comp_magma_gsea_twas_results:
  input:
    "{outdir}/results/{gwas}/magma/magma_drug_targetor_atc_l3_res.csv",
    "{outdir}/results/{gwas}/twas/{gwas}_twas_GW_clean.txt.gz"
  output:
    "{outdir}/results/{gwas}/magma/magma_drug_targetor_twas_comp.csv"
  benchmark:
    "{outdir}/benchmarks/comp_magma_gsea_twas_results_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/comp_magma_gsea_twas_results-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/comp_magma_gsea_twas_results.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

# Perform tissue specific enrichment analysis
rule magma_tissue_spec:
  input:
    "{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw",
    f"{resdir}/data/gtex/GTEx_v8_group.tsv"
  output:
    "{outdir}/results/{gwas}/magma/magma_tissue_spec.gsa.out"
  benchmark:
    "{outdir}/benchmarks/magma_tissue_spec_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/magma_tissue_spec-{gwas}.log"
  shell:
    "{params.resdir}/software/magma/magma \
      --gene-results {outdir}/results/{wildcards.gwas}/magma/magma_gene_level.genes.raw \
      --gene-covar {params.resdir}/data/gtex/GTEx_v8_tissue.tsv \
      --model direction-covar=greater condition-hide=Average \
      --out {outdir}/results/{wildcards.gwas}/magma/magma_tissue_spec > {log} 2>&1"

# Perform tissue group enrichment analysis
rule magma_tissue_group:
  input:
    "{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw",
    f"{resdir}/data/gtex/GTEx_v8_group.tsv"
  output:
    "{outdir}/results/{gwas}/magma/magma_tissue_group.gsa.out"
  benchmark:
    "{outdir}/benchmarks/magma_tissue_group_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/magma_tissue_group-{gwas}.log"
  shell:
    "{params.resdir}/software/magma/magma \
      --gene-results {outdir}/results/{wildcards.gwas}/magma/magma_gene_level.genes.raw \
      --gene-covar {params.resdir}/data/gtex/GTEx_v8_group.tsv \
      --model direction-covar=greater condition-hide=Average \
      --out {outdir}/results/{wildcards.gwas}/magma/magma_tissue_group > {log} 2>&1"

# Perform conditional analysis of tissues
rule magma_tissue_conditional:
  input:
    "{outdir}/results/{gwas}/magma/magma_tissue_spec.gsa.out",
    f"{workflow.basedir}/scripts/magma_tissue_conditional.R"
  output:
    touch("{outdir}/results/{gwas}/magma/magma_property_conditional.done")
  benchmark:
    "{outdir}/benchmarks/magma_tissue_conditional_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file= config['config_file']
  log:
    "{outdir}/logs/magma_tissue_conditional-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/magma_tissue_conditional.R --pipeline_dir {workflow.basedir} \
      --config_file {params.config_file} \
      --gwas {wildcards.gwas} > {log} 2>&1"

rule magma_tissue_conditional_all:
  input: expand(f"{outdir}/results/{{gwas}}/magma/magma_property_conditional.done", gwas=gwas_list_df_eur['name'])

# BrainSpan developmental gene-property enrichment (FUMA-consistent): bs_type is
# 'stage' (11 general developmental stages) or 'age' (29 ages).
BRAINSPAN_COVAR = {'stage': 'BrainSpan_dev_stage.tsv', 'age': 'BrainSpan_age.tsv'}

rule magma_brainspan_spec:
  input:
    "{outdir}/results/{gwas}/magma/magma_gene_level.genes.raw",
    f"{resdir}/data/brainspan/BrainSpan_dev_stage.tsv",
    f"{resdir}/data/brainspan/BrainSpan_age.tsv"
  output:
    "{outdir}/results/{gwas}/magma/magma_brainspan_{bs_type}.gsa.out"
  wildcard_constraints:
    bs_type="stage|age"
  benchmark:
    "{outdir}/benchmarks/magma_brainspan_spec_{bs_type}_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir,
    covar=lambda w: f"{resdir}/data/brainspan/{BRAINSPAN_COVAR[w.bs_type]}"
  log:
    "{outdir}/logs/magma_brainspan_spec_{bs_type}-{gwas}.log"
  shell:
    "{params.resdir}/software/magma/magma \
      --gene-results {outdir}/results/{wildcards.gwas}/magma/magma_gene_level.genes.raw \
      --gene-covar {params.covar} \
      --model direction-covar=greater condition-hide=Average \
      --out {outdir}/results/{wildcards.gwas}/magma/magma_brainspan_{wildcards.bs_type} > {log} 2>&1"

# Conditional analysis of BrainSpan labels (same step-down as tissues)
rule magma_brainspan_conditional:
  input:
    "{outdir}/results/{gwas}/magma/magma_brainspan_{bs_type}.gsa.out",
    f"{workflow.basedir}/scripts/magma_tissue_conditional.R"
  output:
    touch("{outdir}/results/{gwas}/magma/magma_brainspan_{bs_type}_conditional.done")
  wildcard_constraints:
    bs_type="stage|age"
  benchmark:
    "{outdir}/benchmarks/magma_brainspan_conditional_{bs_type}_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file= config['config_file'],
    covar=lambda w: f"{resdir}/data/brainspan/{BRAINSPAN_COVAR[w.bs_type]}"
  log:
    "{outdir}/logs/magma_brainspan_conditional_{bs_type}-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/magma_tissue_conditional.R --pipeline_dir {workflow.basedir} \
      --config_file {params.config_file} \
      --gwas {wildcards.gwas} \
      --gsa {input[0]} \
      --covar {params.covar} \
      --out_prefix {outdir}/results/{wildcards.gwas}/magma/magma_brainspan_{wildcards.bs_type}_conditional > {log} 2>&1"
