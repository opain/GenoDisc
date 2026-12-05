##########
# MWAS with MIMOSA whole-blood DNAm models - INTERNAL / EXPERIMENTAL
##########
# Methylome-wide association study using the MIMOSA blood DNAm prediction
# models (Melton et al. 2024, Epigenetics; Zenodo 8400313; trained on GoDMC
# EUR mQTL summary statistics, n=27,750, 450K array). See
# docs/methods/mwas_mimosa.md.
#
# Deliberately self-contained and separate from TWAS: the weights live outside
# data/fusion_snp_weights/ and outside panels/registry.yaml, results go to
# {outdir}/results/{gwas}/mwas/mimosa/, and nothing here feeds feature_pred,
# combine_twas, TWAS-GSEA, DrugTargetor, report.smk or package_results.
# Not exposed in the web app or the viewer. Run with:
#   snakemake mwas_mimosa_all --config mwas_mimosa=T ...
#
# The model files are converted to FUSION format (scripts/prep_mimosa.R) and
# tested with FUSION.assoc_test.R, which computes the same weighted z-score as
# MIMOSA-MWAS.R but also aligns the LD reference to the weight allele (MIMOSA's
# script does not) and imputes GWAS Z for missing weight SNPs, as for TWAS.

MWAS_MIMOSA = config.get('mwas_mimosa', 'F')
if MWAS_MIMOSA not in ('T', 'F'):
    print(f"Error: mwas_mimosa must be 'T' or 'F' (got {MWAS_MIMOSA!r}).")
    sys.exit(1)

# EUR only, mirroring the existing EUR-only analyses (rG, GCSC), which expand
# over gwas_list_df_eur: MIMOSA models are EUR-trained and use the EUR LD ref.
if MWAS_MIMOSA == 'T':
    _mwas_non_eur = gwas_list_df.loc[gwas_list_df['population'] != 'EUR', 'name'].tolist()
    if len(gwas_list_df_eur) == 0:
        print("Error: mwas_mimosa is 'T' but no GWAS in gwas_list has population EUR; "
              "MIMOSA MWAS is EUR-only.")
        sys.exit(1)
    if _mwas_non_eur:
        print(f"Note: mwas_mimosa is EUR-only; skipping non-EUR GWAS: {', '.join(_mwas_non_eur)}")

MIMOSA_PANEL = "MIMOSA.BLOOD.DNAM"
MIMOSA_N = 27750
MIMOSA_DIR = f"{resdir}/data/mwas_weights/{MIMOSA_PANEL}"
# Zenodo 8400313 (CC BY 4.0); md5 from the Zenodo record, verified 2026-12-04.
MIMOSA_URL = "https://zenodo.org/records/8400313/files/MIMOSA-Models.zip?download=1"
MIMOSA_MD5 = "2a4be3b8af1ca1d489e8e2df8fba515e"
# 450K CpG coordinates (hg19) used by MIMOSA-MWAS.R; pinned to a MIMOSA repo commit (MIT).
MIMOSA_ANNO_URL = ("https://raw.githubusercontent.com/ChongWuLab/MIMOSA/"
                   "989e3693586c467d47b2154a42ba2124ad318e4c/IlluminaHumanMethylation450kanno.rds")
MIMOSA_ANNO_MD5 = "8f7eafe1d537ac03bb2460c531b2d3b1"

rule prep_mimosa_weights:
  output:
    f"{MIMOSA_DIR}/{MIMOSA_PANEL}.pos"
  resources:
    mem_mb=8000
  benchmark:
    f"{resdir}/benchmarks/prep_mimosa_weights.tsv"
  conda:
    "../envs/main.yaml"
  params:
    url=MIMOSA_URL, md5=MIMOSA_MD5, anno_url=MIMOSA_ANNO_URL, anno_md5=MIMOSA_ANNO_MD5,
    d=MIMOSA_DIR, panel=MIMOSA_PANEL, n=MIMOSA_N
  log:
    f"{resdir}/logs/prep_mimosa_weights.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.d}; t={params.d}/dl; rm -rf $t; mkdir -p $t; "
    "curl -fsSL '{params.url}' -o $t/models.zip; echo '{params.md5}  '$t/models.zip | md5sum -c -; "
    "curl -fsSL '{params.anno_url}' -o {params.d}/IlluminaHumanMethylation450kanno.rds; "
    "echo '{params.anno_md5}  '{params.d}/IlluminaHumanMethylation450kanno.rds | md5sum -c -; "
    "unzip -q $t/models.zip -d $t; rm -f $t/models.zip; "
    "Rscript --vanilla {workflow.basedir}/scripts/prep_mimosa.R --models_dir $t/MIMOSAWeights "
    "--anno {params.d}/IlluminaHumanMethylation450kanno.rds --out_dir {params.d} "
    "--panel {params.panel} --n {params.n}; rm -rf $t) > {log} 2>&1"

# FUSION peak memory is driven by the per-chromosome dense LD reference (same
# '.fusion.' reference as the dense TWAS panels; values as in run_twas).
def _mwas_mem_mb(wildcards, attempt):
    base = {
        "1":  30000, "2":  32000, "3":  26000, "4":  26000, "5":  24000,
        "6":  24000, "7":  24000, "8":  22000, "9":  16000, "10": 20000,
        "11": 20000, "12": 20000, "13": 14000, "14": 12000, "15": 12000,
        "16": 12000, "17": 12000, "18": 12000, "19": 10000, "20": 10000,
        "21":  8000, "22":  8000,
    }[str(wildcards.chr)]
    return base * attempt

def _mwas_sumstats(w):
    # Guard direct file requests for non-EUR GWAS (the target only expands EUR).
    if _pop(w) != 'EUR':
        raise ValueError(f"mwas_mimosa is EUR-only; GWAS {w.gwas} has population {_pop(w)}.")
    return f"{outdir}/results/{w.gwas}/gwas_sumstat/{w.gwas}.cleaned.munged.sumstats.gz"

rule run_mwas_mimosa:
  resources:
    mem_mb=_mwas_mem_mb
  input:
    sumstats=_mwas_sumstats,
    fusion=rules.install_fusion.output,
    plink2r=rules.install_plink2R.output,
    ref=rules.prep_1kg.output,
    weights=rules.prep_mimosa_weights.output
  output:
    res="{outdir}/results/{gwas}/mwas/mimosa/chr/{gwas}_mwas_mimosa_chr{chr}",
    log="{outdir}/results/{gwas}/mwas/mimosa/chr/{gwas}_mwas_mimosa_chr{chr}.fusion.log"
  benchmark:
    "{outdir}/benchmarks/run_mwas_mimosa_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir, d=MIMOSA_DIR,
    ref_prefix=f"{resdir}/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.fusion.chr"
  shell:
    "Rscript --vanilla {params.resdir}/software/fusion/FUSION.assoc_test.R \
    --sumstats {input.sumstats} \
    --weights {input.weights} \
    --weights_dir {params.d} \
    --ref_ld_chr {params.ref_prefix} \
    --out {output.res} \
    --chr {wildcards.chr} > {output.log} 2>&1"

rule combine_mwas_mimosa:
  input:
    res=lambda w: expand("{outdir}/results/{gwas}/mwas/mimosa/chr/{gwas}_mwas_mimosa_chr{chr}",
                         outdir=outdir, gwas=w.gwas, chr=chromosomes),
    logs=lambda w: expand("{outdir}/results/{gwas}/mwas/mimosa/chr/{gwas}_mwas_mimosa_chr{chr}.fusion.log",
                          outdir=outdir, gwas=w.gwas, chr=chromosomes),
    pos=rules.prep_mimosa_weights.output
  output:
    "{outdir}/results/{gwas}/mwas/mimosa/{gwas}_mwas_mimosa.txt.gz",
    "{outdir}/results/{gwas}/mwas/mimosa/{gwas}_mwas_mimosa.dropped.tsv",
    "{outdir}/results/{gwas}/mwas/mimosa/{gwas}_mwas_mimosa.summary.tsv"
  conda:
    "../envs/main.yaml"
  params:
    d=MIMOSA_DIR, panel=MIMOSA_PANEL, chrs=",".join(str(c) for c in chromosomes),
    out="{outdir}/results/{gwas}/mwas/mimosa/{gwas}_mwas_mimosa"
  log:
    "{outdir}/logs/combine_mwas_mimosa-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/combine_mwas_mimosa.R \
    --res $(echo {input.res} | tr ' ' ',') --logs $(echo {input.logs} | tr ' ' ',') \
    --pos {input.pos} --models {params.d}/{params.panel}.models.tsv \
    --prep_dropped {params.d}/{params.panel}.dropped.tsv \
    --chr {params.chrs} --out {params.out} > {log} 2>&1"

def _mwas_mimosa_all_input(w):
    if MWAS_MIMOSA != 'T':
        raise ValueError("mwas_mimosa_all requested but mwas_mimosa is not 'T'; "
                         "run with --config mwas_mimosa=T.")
    return expand("{outdir}/results/{gwas}/mwas/mimosa/{gwas}_mwas_mimosa.txt.gz",
                  outdir=outdir, gwas=gwas_list_df_eur['name'])

rule mwas_mimosa_all:
  input: _mwas_mimosa_all_input

##########
# Polymethylation score files (pT + clump) - INTERNAL / EXPERIMENTAL
##########
# The MIMOSA models are predicted into the EUR reference with FeaturePred, the
# CpG-CpG correlation of predicted methylation is stored as a signed sparse
# matrix, and each GWAS's MWAS results are p-value thresholded and clumped with
# IFRisk (as for polytranscriptomic scores). Output: the clumped CpGs and their
# MWAS Z, to be used as score weights. Run with:
#   snakemake mwas_mimosa_pms_all --config mwas_mimosa=T mwas_mimosa_pms=T ...

MWAS_MIMOSA_PMS = config.get('mwas_mimosa_pms', 'F')
if MWAS_MIMOSA_PMS not in ('T', 'F'):
    print(f"Error: mwas_mimosa_pms must be 'T' or 'F' (got {MWAS_MIMOSA_PMS!r}).")
    sys.exit(1)
if MWAS_MIMOSA_PMS == 'T' and MWAS_MIMOSA != 'T':
    print("Error: mwas_mimosa_pms is 'T' but mwas_mimosa is not 'T'; the score files need the MWAS results.")
    sys.exit(1)

MIMOSA_PRED_DIR = f"{resdir}/data/predicted_methylation/{MIMOSA_PANEL}"
MIMOSA_PRED = f"{MIMOSA_PRED_DIR}/Reference_Methylation_{MIMOSA_PANEL}.txt.gz"
# Clumping (IFRisk): r2 0.1 between predicted CpGs within +/-5 Mb (after IFRisk's
# +/-0.5 Mb padding of each feature), MHC reduced to its top CpG, IFRisk's pTs.
MWAS_PMS_CLUMP_R2 = 0.1
MWAS_PMS_COR_WINDOW = 5e6
MWAS_PMS_PTS = "5e-1,1e-1,5e-2,1e-2,1e-3,1e-4,1e-5,1e-6"

rule install_ifrisk:
  output:
    f"{resdir}/software/IFRisk/IFRisk.V1.0.R"
  benchmark:
    f"{resdir}/benchmarks/install_ifrisk.tsv"
  conda:
    "../envs/main.yaml"
  params:
    d=f"{resdir}/software/IFRisk"
  log:
    f"{resdir}/logs/install_ifrisk.log"
  shell:
    "(set -e; rm -rf {params.d}; git clone https://github.com/opain/Inferred-functional-risk-scoring.git {params.d}; \
    cd {params.d}; git reset --hard bc90d07507d84cbd411133cf9271a11045121276) > {log} 2>&1"

# FeaturePred is run with --all_mod T: its default model choice uses the
# cv.performance p-value, which is NA for MIMOSA (one model per CpG file).
rule predict_mimosa_methylation:
  resources:
    mem_mb=40000,
    cpus=8,
    runtime=720
  input:
    rules.install_feature_pred.output,
    rules.install_pigz.output,
    rules.prep_1kg.output,
    pos=rules.prep_mimosa_weights.output
  output:
    pred=MIMOSA_PRED,
    unpredicted=f"{MIMOSA_PRED_DIR}/{MIMOSA_PANEL}.unpredicted.tsv"
  benchmark:
    f"{resdir}/benchmarks/predict_mimosa_methylation.tsv"
  conda:
    "../envs/main.yaml"
  params:
    resdir=resdir, d=MIMOSA_DIR, od=MIMOSA_PRED_DIR, panel=MIMOSA_PANEL
  log:
    f"{resdir}/logs/predict_mimosa_methylation.log"
  shell:
    "(set -e; t={params.od}/featurepred; rm -rf $t; mkdir -p $t; \
    Rscript --vanilla {params.resdir}/software/Predicting-TWAS-features/FeaturePred.V2.0.R \
      --PLINK_prefix_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr \
      --weights {input.pos} --weights_dir {params.d} \
      --ref_ld_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr \
      --targ_pred F --save_ref_expr T --save_score F --all_mod T \
      --plink plink --ref_maf {params.resdir}/data/1kg_hgdp/1KG.Phase3.EUR.MAF_001.chr \
      --pigz {params.resdir}/software/pigz/pigz/pigz --memory 30000 --n_cores 8 --output $t; \
    cat $t/FeaturePredictions.log; \
    Rscript --vanilla {workflow.basedir}/scripts/format_mimosa_pred.R \
      --pred $t/Reference_Expression/Reference_Expression_{params.panel}.txt.gz --pos {input.pos} \
      --panel {params.panel} --out {output.pred} --unpredicted {output.unpredicted}; \
    rm -rf $t) > {log} 2>&1"

rule build_mimosa_cormat:
  resources:
    mem_mb=32000
  input:
    pred=MIMOSA_PRED,
    pos=rules.prep_mimosa_weights.output
  output:
    f"{MIMOSA_PRED_DIR}/{MIMOSA_PANEL}.CorMat.RDS"
  benchmark:
    f"{resdir}/benchmarks/build_mimosa_cormat.tsv"
  conda:
    "../envs/main.yaml"
  params:
    cor_window=MWAS_PMS_COR_WINDOW
  log:
    f"{resdir}/logs/build_mimosa_cormat.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/mwas_cormat.R --pred {input.pred} --pos {input.pos} \
    --cor_window {params.cor_window} --pad 5e5 --min_r2 0.01 --out {output} > {log} 2>&1"

rule mwas_mimosa_pms:
  resources:
    mem_mb=16000
  input:
    mwas="{outdir}/results/{gwas}/mwas/mimosa/{gwas}_mwas_mimosa.txt.gz",
    pred=MIMOSA_PRED,
    ifrisk=rules.install_ifrisk.output
  output:
    "{outdir}/results/{gwas}/mwas/mimosa/pms/{gwas}_mwas_mimosa_pms.score.txt.gz",
    "{outdir}/results/{gwas}/mwas/mimosa/pms/{gwas}_mwas_mimosa_pms.NFeat.tsv"
  benchmark:
    "{outdir}/benchmarks/mwas_mimosa_pms_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    out="{outdir}/results/{gwas}/mwas/mimosa/pms/{gwas}_mwas_mimosa_pms",
    r2=MWAS_PMS_CLUMP_R2, window=MWAS_PMS_COR_WINDOW, pts=MWAS_PMS_PTS
  log:
    "{outdir}/logs/mwas_mimosa_pms-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/run_mwas_pms.R --mwas {input.mwas} --pred {input.pred} \
    --ifrisk {input.ifrisk} --clump_r2 {params.r2} --cor_window {params.window} --pts {params.pts} \
    --out {params.out} > {log} 2>&1"

def _mwas_mimosa_pms_all_input(w):
    if MWAS_MIMOSA_PMS != 'T':
        raise ValueError("mwas_mimosa_pms_all requested but mwas_mimosa_pms is not 'T'; "
                         "run with --config mwas_mimosa=T mwas_mimosa_pms=T.")
    return (expand("{outdir}/results/{gwas}/mwas/mimosa/pms/{gwas}_mwas_mimosa_pms.score.txt.gz",
                   outdir=outdir, gwas=gwas_list_df_eur['name'])
            + rules.build_mimosa_cormat.output)

rule mwas_mimosa_pms_all:
  input: _mwas_mimosa_pms_all_input
