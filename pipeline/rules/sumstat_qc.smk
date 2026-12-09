##########
# Analyse GWAS summary statistics
##########

##
# QC and format GWAS summary statistics
##

# Read in GWAS list
gwas_list_df = pd.read_table(config["gwas_list"], sep=' ')

# Subset to EUR-based GWAS
gwas_list_df_eur = gwas_list_df.loc[gwas_list_df['population'] == 'EUR']

# Subset to GWAS with a published SBayesRC eigen LD reference (EUR/EAS/AFR).
# SBayesRC is run per these populations; AMR/SAS are skipped.
gwas_list_df_sbrc = gwas_list_df.loc[gwas_list_df['population'].isin(['EUR', 'EAS', 'AFR'])]

# Subset to GWAS with a pre-computed BLD-LDAK HapMap3 tagging file for SumHer.
# Populations use the reference's gnomAD codes (EUR/EAS/AFR/CSA); CSA reuses the
# SAS tagging (see _sumher_pop_map). AMR/MID have no tagging file and are skipped.
gwas_list_df_sumher = gwas_list_df.loc[gwas_list_df['population'].isin(['EUR', 'EAS', 'AFR', 'CSA'])]

# Path to bivariate LDSC secondary list (NA when not configured).
# Read only as a path for input-staleness tracking; per-pair file existence is
# verified at runtime so a missing secondary fails in isolation (NA row) rather
# than at parse time.
gencor_gwas_list_path = config.get("gencor_gwas_list", "NA")


def ldsc_gencor_runtime(wildcards, attempt):
    """Adaptive SLURM walltime (minutes) for ldsc_gencor: the rule runs one
    ldsc.py --rg per reference GWAS in the gencor list, so its time scales with
    the number of references selected - and the reference catalogue grows over
    time, so a fixed limit would eventually be too small. Budget ~30s/reference
    (x1.5 margin) on top of a ~3 min munge/setup base, floored at 15 min, and
    attempt-scaled so a rare overrun retries with more time (see restart-times).
    Falls back to a large reference count if the list can't be read."""
    try:
        with open(gencor_gwas_list_path) as fh:
            n_ref = max(0, sum(1 for line in fh if line.strip()) - 1)
    except OSError:
        n_ref = 100
    minutes = 3 + (45 * n_ref + 59) // 60   # 3-min base + ceil(1.5 * 30s * n_ref / 60)
    return max(15, minutes) * attempt


rule sumstat_prep_i:
  resources:
    mem_mb=lambda wildcards, input: max(
      8000,
      int(3500 + (16 * os.path.getsize(input[2]) / 1024**2))
    )
  input:
    rules.prep_1kg.output,
    rules.install_genoutils.output,
    lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'path'].iloc[0],
    f"{resdir}/data/ldsc/w_hm3.snplist"
  output:
    # Strand-ambiguous (A/T, C/G) variants are split by use (scripts/split_ambig.R):
    # .cleaned.gz and the munged copies are non-ambiguous only (strand-safe default for
    # any analysis aligning signed effects to external data: SMR, FUSION, LDSC, SumHer,
    # SBayesRC); .incl_ambig.gz keeps them for strand-insensitive analyses (plots, clumping,
    # MAGMA, PoPS); .finemap.gz adds those whose strand was established, for COJO/SuSiE.
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.gz",
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.munged.sumstats.gz",
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.incl_ambig.gz",
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.finemap.gz",
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.strand_check.json",
    # HapMap3 merge-alleles copy for LDSC (h2/rg); the full .munged file above is
    # kept for FUSION TWAS, whose weight panels can be denser than HapMap3.
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.munged.mergealleles.sumstats.gz",
    # Attrition reporting (additive; cleaned outputs above are unchanged):
    # per-variant files of QC-removed and QC-retained variants with P < removed_p_thresh, both in the
    # original user-build SNP/CHR/BP/P (removed also carries +reason). The retained file matches the
    # removed file's build so the lost-signal check can compare them on one build (cleaned.gz is on
    # GRCh37). Plus raw-input (pre-reference) thinned Manhattan data with a removed flag/reason.
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.removed.gz",
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.retained.gz",
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.manhattan_raw.rds"
  benchmark:
    f"{outdir}/benchmarks/sumstat_prep_i_{{gwas}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    outdir=config["outdir"],
    config_file = config["config_file"],
    population= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0],
    n= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'n'].iloc[0],
    path= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'path'].iloc[0],
    resdir=resdir,
    # Per-SHA GenoUtils library (see rule install_genoutils). Exported as
    # R_LIBS_USER below so both the system.file lookup and the cleaner's own
    # library(GenoUtils) resolve the pinned copy rather than any build in the
    # shared conda env.
    genoutils_lib=f"{resdir}/software/genoutils/{GENOUTILS_SHA}",
    # When the run is restricted to a single chromosome (e.g. chromosomes: [22]
    # for test mode, or a chr-restricted input like the chr22 demo), pass it to
    # sumstat_cleaner's --test so ref_harmonise only harmonises that chromosome.
    # Without it, ref_harmonise defaults to chr 1:22 and merge()s an empty target
    # chunk for the absent chromosomes -> "'by' must specify a uniquely valid
    # column". Omitted for full genome-wide runs (unchanged behaviour).
    test_arg=("--test " + str(chromosomes[0])) if len(chromosomes) == 1 else "",
    # P-value threshold for the per-variant removed-variant file (see config.yaml).
    removed_p_thresh=config.get('removed_p_thresh', 1e-5),
    # User-configurable QC thresholds (see config.yaml). Defaults match
    # sumstat_cleaner.R's own, so configs without these keys are unchanged.
    info=config.get('info', 0.9),
    maf=config.get('maf', 0.01),
    maf_diff=config.get('maf_diff', 0.2),
    # Use strand-established ambiguous variants in COJO/fine-mapping (see config.yaml).
    ambig_finemap=config.get('ambig_finemap', 'T')
  log:
    f"{outdir}/logs/sumstat_prep_i-{{gwas}}.log"
  shell:
    """
    export R_LIBS_USER={params.genoutils_lib}
    (sumstat_cleaner_script=$(Rscript --vanilla -e 'cat(system.file("scripts", "sumstat_cleaner.R", package = "GenoUtils"))')
    Rscript --vanilla $sumstat_cleaner_script \
      --sumstats {params.path} \
      --n {params.n} \
      --ref_chr {params.resdir}/data/1kg_hgdp/1KG.Phase3.MAF_001.chr \
      --population {params.population} \
      --munged T \
      --merge_alleles {params.resdir}/data/ldsc/w_hm3.snplist \
      --removed_p_thresh {params.removed_p_thresh} \
      --info {params.info} \
      --maf {params.maf} \
      --maf_diff {params.maf_diff} \
      --ambig_strand_resolve T \
      {params.test_arg} \
      --output {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned && \
    Rscript --vanilla {workflow.basedir}/scripts/split_ambig.R \
      --prefix {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned \
      --ambig_finemap {params.ambig_finemap}) > {log} 2>&1
    """

rule sumstat_prep:
  input: expand(f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.gz", gwas=gwas_list_df['name'])

###
# Summarise genome-wide significant signals removed during QC (lost signals)
###

# Reads the per-variant removed-variant file (written by sumstat_prep_i / the GenoUtils
# cleaner) plus the cleaned sumstats, and summarises removed genome-wide significant
# variants: counts by reason, approximate 1 Mb loci around each lead removed variant, and
# a flag for loci where every GW-significant variant was removed (lost signal) vs loci that
# still retain a variant. A standalone rule (rather than extending manhattan_plot) so it
# runs whenever QC runs, independent of the clump-gated Manhattan inputs.
rule lost_signals:
  input:
    removed=f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.removed.gz",
    retained=f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.retained.gz",
    cleaned=f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.incl_ambig.gz",
    script=f"{workflow.basedir}/scripts/summarise_lost_signals.R",
    functions=f"{workflow.basedir}/scripts/functions/lost_signals_functions.R"
  output:
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.lost_signals.rds"
  benchmark:
    f"{outdir}/benchmarks/lost_signals_{{gwas}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    f"{outdir}/logs/lost_signals-{{gwas}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/summarise_lost_signals.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Calculate median effective sample size
###

# FUSION requires this parameter to be specified despite having the N column in the sumstats
rule retrieve_N:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.sumstats.gz"
  output:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.median_N.txt"
  benchmark:
    "{outdir}/benchmarks/retrieve_N_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    "{outdir}/logs/retrieve_N-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/median_n.R --pipeline_dir {workflow.basedir} --munged {input} --out {output} > {log} 2>&1"

###
# Run LDSC
###

# LDSC SNP-h2 LD-score reference per GWAS population. EUR keeps the classic
# per-chromosome eur_w_ld_chr (so existing EUR h2 estimates are unchanged);
# non-EUR uses the PanUKB genome-wide LD scores UKBB.{POP}.rsid, which ldsc.py
# reads via --ref-ld/--w-ld (single prefix), not --ref-ld-chr.
def _ldsc_pop(w):
    return gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0]

def _ldsc_ldscore_input(w):
    if _ldsc_pop(w) == 'EUR':
        return f"{resdir}/data/ldsc/eur_w_ld_chr/10.l2.ldscore.gz"
    return f"{resdir}/data/ld_scores/download_ldscores_panukb.done"

def _ldsc_ld_args(w):
    pop = _ldsc_pop(w)
    if pop == 'EUR':
        return (f"--ref-ld-chr {resdir}/data/ldsc/eur_w_ld_chr/ "
                f"--w-ld-chr {resdir}/data/ldsc/eur_w_ld_chr/")
    return (f"--ref-ld {resdir}/data/ld_scores/UKBB.{pop}.rsid "
            f"--w-ld {resdir}/data/ld_scores/UKBB.{pop}.rsid")

rule ldsc:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.mergealleles.sumstats.gz",
    f"{resdir}/software/ldsc/",
    _ldsc_ldscore_input,
    f"{resdir}/data/ldsc/w_hm3.snplist"
  output:
    "{outdir}/results/{gwas}/ldsc/{gwas}_ldsc_res.log"
  benchmark:
    "{outdir}/benchmarks/ldsc_{gwas}.tsv"
  conda:
    "../envs/ldsc.yaml"
  params:
    resdir=resdir,
    ld_args=_ldsc_ld_args
  log:
    "{outdir}/logs/ldsc-{gwas}.log"
  shell:
    "(mkdir -p {outdir}/results/{wildcards.gwas}/ldsc/; python2.7 {params.resdir}/software/ldsc/ldsc.py \
      --h2 {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.munged.mergealleles.sumstats.gz \
      {params.ld_args} \
      --out {outdir}/results/{wildcards.gwas}/ldsc/{wildcards.gwas}_ldsc_res) > {log} 2>&1"

###
# Bivariate LDSC (genetic correlation)
###

rule ldsc_gencor:
  resources:
    runtime=ldsc_gencor_runtime
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.mergealleles.sumstats.gz",
    f"{resdir}/software/ldsc/",
    f"{resdir}/data/ldsc/eur_w_ld_chr/10.l2.ldscore.gz",
    f"{resdir}/data/ldsc/w_hm3.snplist",
    gencor_gwas_list_path
  output:
    touch("{outdir}/results/{gwas}/gencor/{gwas}_gencor_pairs.done")
  benchmark:
    "{outdir}/benchmarks/ldsc_gencor_{gwas}.tsv"
  conda:
    "../envs/ldsc.yaml"
  params:
    resdir=resdir,
    gencor_list=gencor_gwas_list_path
  log:
    "{outdir}/logs/ldsc_gencor-{gwas}.log"
  shell:
    """
    (mkdir -p {outdir}/results/{wildcards.gwas}/gencor/

    # Pre-check: every secondary file in the path column must exist. If any are
    # missing we abort the rule rather than write NA rows, so typos in the
    # gencor_gwas_list are surfaced immediately. Missing-secondary is treated
    # as a configuration error; other per-pair runtime failures (e.g. LDSC
    # crashes on malformed sumstats) still record NA via the || fallback below.
    missing=$(tail -n +2 {params.gencor_list} | awk '{{print $1, $2}}' | while read name path; do
      [ -f "${{path}}" ] || echo "  ${{name}} -> ${{path}}"
    done)
    if [ -n "$missing" ]; then
      echo "ERROR: secondary GWAS files listed in {params.gencor_list} are missing:"
      echo "$missing"
      exit 1
    fi

    tail -n +2 {params.gencor_list} | awk '{{print $1, $2}}' | while read name path; do
      out_prefix={outdir}/results/{wildcards.gwas}/gencor/{wildcards.gwas}__${{name}}
      python2.7 {params.resdir}/software/ldsc/ldsc.py \
        --rg {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.munged.mergealleles.sumstats.gz,${{path}} \
        --ref-ld-chr {params.resdir}/data/ldsc/eur_w_ld_chr/ \
        --w-ld-chr {params.resdir}/data/ldsc/eur_w_ld_chr/ \
        --out ${{out_prefix}} \
        || echo "GENCOR_PAIR_FAILED: ${{name}}" >> ${{out_prefix}}.log
    done) > {log} 2>&1
    """

rule process_ldsc_gencor:
  input:
    "{outdir}/results/{gwas}/gencor/{gwas}_gencor_pairs.done"
  output:
    "{outdir}/results/{gwas}/gencor/{gwas}_gencor_res.csv"
  benchmark:
    "{outdir}/benchmarks/process_ldsc_gencor_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_ldsc_gencor-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_ldsc_gencor.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Within-primary-list bivariate LDSC (gencor among the GWAS the user submitted)
#
# Gated by config[gencor_within_gwas_list] (T/F). Independent of the reference-
# panel gencor above; either or both can be enabled in the same run. Reuses
# every primary's {gwas}.cleaned.munged.mergealleles.sumstats.gz (produced by
# sumstat_prep_i), so no new preprocessing.
###

rule build_gencor_within_list:
  # Emit the per-primary "secondary" list for ldsc_gencor_within: every OTHER
  # EUR primary in gwas_list, with path = the mergealleles file that
  # sumstat_prep_i writes. Schema matches gencor_gwas_list so the downstream
  # rule + process_ldsc_gencor.R can consume it unchanged.
  output:
    "{outdir}/results/{gwas}/gencor_within/{gwas}_gencor_within_list.txt"
  run:
    import os
    os.makedirs(os.path.dirname(output[0]), exist_ok=True)
    others = gwas_list_df_eur[gwas_list_df_eur['name'] != wildcards.gwas]
    with open(output[0], 'w') as fh:
      fh.write("name path population n sampling prevalence mean sd label\n")
      for _, r in others.iterrows():
        path = f"{wildcards.outdir}/results/{r['name']}/gwas_sumstat/{r['name']}.cleaned.munged.mergealleles.sumstats.gz"
        # Wrap label in quotes to preserve embedded spaces (matches the format
        # of tests/gencor_gwas_list_test_full.txt).
        label = str(r.get('label', r['name'])).replace('"', '')
        fh.write(f'{r["name"]} {path} {r["population"]} {r["n"]} {r["sampling"]} {r["prevalence"]} {r["mean"]} {r["sd"]} "{label}"\n')

rule ldsc_gencor_within:
  # Bivariate LDSC of {gwas} vs every other EUR primary. Mirrors ldsc_gencor
  # (structure, failure marker, log location) but iterates the synthesised
  # within-list and outputs to gencor_within/.
  input:
    within_list="{outdir}/results/{gwas}/gencor_within/{gwas}_gencor_within_list.txt",
    primary="{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.munged.mergealleles.sumstats.gz",
    # Force DAG ordering: every EUR primary's mergealleles file must exist
    # before we try to correlate against it. expand() over gwas_list_df_eur.
    all_primaries=expand("{{outdir}}/results/{other}/gwas_sumstat/{other}.cleaned.munged.mergealleles.sumstats.gz",
                        other=gwas_list_df_eur['name']),
    ldsc_dir=f"{resdir}/software/ldsc/",
    ld_scores=f"{resdir}/data/ldsc/eur_w_ld_chr/10.l2.ldscore.gz",
    hm3=f"{resdir}/data/ldsc/w_hm3.snplist"
  output:
    touch("{outdir}/results/{gwas}/gencor_within/{gwas}_gencor_within_pairs.done")
  benchmark:
    "{outdir}/benchmarks/ldsc_gencor_within_{gwas}.tsv"
  conda:
    "../envs/ldsc.yaml"
  params:
    resdir=resdir
  log:
    "{outdir}/logs/ldsc_gencor_within-{gwas}.log"
  shell:
    """
    (mkdir -p {outdir}/results/{wildcards.gwas}/gencor_within/

    # Header-only list (single EUR primary in gwas_list) is a valid no-op.
    if [ "$(tail -n +2 {input.within_list} | wc -l)" -eq 0 ]; then
      echo "gencor_within: no other EUR primaries; skipping."
      exit 0
    fi

    # All secondary paths are pipeline outputs, so they should exist by DAG
    # construction. Match ldsc_gencor's pre-check anyway to surface any DAG
    # inconsistency as a clear config error rather than an LDSC crash.
    missing=$(tail -n +2 {input.within_list} | awk '{{print $1, $2}}' | while read name path; do
      [ -f "${{path}}" ] || echo "  ${{name}} -> ${{path}}"
    done)
    if [ -n "$missing" ]; then
      echo "ERROR: within-list mergealleles files missing (DAG inconsistency?):"
      echo "$missing"
      exit 1
    fi

    tail -n +2 {input.within_list} | awk '{{print $1, $2}}' | while read name path; do
      out_prefix={outdir}/results/{wildcards.gwas}/gencor_within/{wildcards.gwas}__${{name}}
      python2.7 {params.resdir}/software/ldsc/ldsc.py \
        --rg {input.primary},${{path}} \
        --ref-ld-chr {params.resdir}/data/ldsc/eur_w_ld_chr/ \
        --w-ld-chr {params.resdir}/data/ldsc/eur_w_ld_chr/ \
        --out ${{out_prefix}} \
        || echo "GENCOR_PAIR_FAILED: ${{name}}" >> ${{out_prefix}}.log
    done) > {log} 2>&1
    """

rule process_ldsc_gencor_within:
  input:
    done="{outdir}/results/{gwas}/gencor_within/{gwas}_gencor_within_pairs.done",
    within_list="{outdir}/results/{gwas}/gencor_within/{gwas}_gencor_within_list.txt"
  output:
    "{outdir}/results/{gwas}/gencor_within/{gwas}_gencor_within_res.csv"
  benchmark:
    "{outdir}/benchmarks/process_ldsc_gencor_within_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_ldsc_gencor_within-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_ldsc_gencor.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} \
      --secondary_list {input.within_list} \
      --gencor_dir {outdir}/results/{wildcards.gwas}/gencor_within \
      --out_csv {output} > {log} 2>&1"

###
# Run LD clumping
###

rule clump:
  input:
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.incl_ambig.gz"
  output:
    touch("{outdir}/results/{gwas}/checks/{gwas}_chr{chr}.clumped.done")
  benchmark:
    "{outdir}/benchmarks/clump_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    population= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0],
    resdir=resdir
  log:
    "{outdir}/logs/clump-{gwas}-chr{chr}.log"
  shell:
    "(mkdir -p {outdir}/results/{wildcards.gwas}/clump; plink \
      --bfile {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr} \
      --chr {wildcards.chr} \
      --maf 0.01 \
      --clump {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.incl_ambig.gz \
      --clump-p1 1e-5 \
      --clump-r2 0.1 \
      --clump-kb 500 \
      --out {outdir}/results/{wildcards.gwas}/clump/{wildcards.gwas}_chr{wildcards.chr}) > {log} 2>&1"

rule clump_all_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/checks/{gwas}_chr{chr}.clumped.done", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/clump_all_chr.done")

###
# Process clumping results
###

rule process_clump:
  input:
    "{outdir}/results/{gwas}/checks/clump_all_chr.done",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/clump/{gwas}.GW.clump.clean.csv"
  benchmark:
    "{outdir}/benchmarks/process_clump_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_clump-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_clump.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Run COJO
###
# Note this is not ideal as we are using the EUR subset of 1KG
# The developers suggest using a reference that matches a large sample in the GWAS
# Or at at least a reference that is >4000 individuals
# Should allow the user to specify a reference of their own

rule cojo:
  input:
    rules.download_gcta.output,
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.finemap.cojo"
  output:
    touch("{outdir}/results/{gwas}/checks/{gwas}_cojo_chr{chr}.done")
  benchmark:
    "{outdir}/benchmarks/cojo_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/ldsc.yaml"
  params:
    population= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0],
    resdir=resdir
  log:
    "{outdir}/logs/cojo-{gwas}-chr{chr}.log"
  shell:
    """
    # GCTA-COJO aborts a chromosome with "Error: too many SNPs..." when the number of
    # independent genome-wide-significant signals exceeds the LD reference sample size
    # (1KG-EUR, ~503). Tolerate ONLY that error so the pipeline can continue with the
    # chromosomes that succeeded (recording a per-chr status); any other GCTA failure
    # still exits non-zero and fails the rule as before.
    mkdir -p {outdir}/results/{wildcards.gwas}/cojo
    pfx={outdir}/results/{wildcards.gwas}/cojo/{wildcards.gwas}_chr{wildcards.chr}
    # Remove any stale per-chr COJO products from a prior run. The .jma.cojo (read
    # by process_cojo.R) and its .cma/.ldr/.badsnps siblings are NOT declared
    # Snakemake outputs (only the check file is), so on a re-run that now selects
    # nothing GCTA writes no new .jma.cojo and an old one would otherwise persist
    # and be mis-read as this run's result.
    rm -f "$pfx".jma.cojo "$pfx".cma.cojo "$pfx".ldr.cojo "$pfx".badsnps
    sf="$pfx".cojo.status
    if {params.resdir}/software/gcta/gcta_v1.94.0Beta_linux_kernel_3_x86_64/gcta_v1.94.0Beta_linux_kernel_3_x86_64_static \
        --bfile {params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr} \
        --chr {wildcards.chr} \
        --maf 0.01 \
        --cojo-file {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.finemap.cojo \
        --cojo-slct \
        --cojo-p 5e-8 \
        --out {outdir}/results/{wildcards.gwas}/cojo/{wildcards.gwas}_chr{wildcards.chr} > {log} 2>&1; then
      echo ok > "$sf"
    elif grep -q 'too many SNPs' {log}; then
      echo reference_too_small > "$sf"
      echo 'NOTE: COJO skipped for chr{wildcards.chr} - independent signals exceed LD reference sample size.' >> {log}
    else
      exit 1
    fi
    """

rule cojo_all_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/checks/{gwas}_cojo_chr{chr}.done", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/cojo_all_chr.done")

###
# Process COJO results
###

rule process_cojo:
  input:
    "{outdir}/results/{gwas}/checks/cojo_all_chr.done",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/cojo/{gwas}.GW.cojo.clean.csv"
  benchmark:
    "{outdir}/benchmarks/process_cojo_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_cojo-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_cojo.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Run Manc-COJO (runs ALONGSIDE GCTA-COJO for comparison; GCTA remains the
# default/packaged method). Same reference, sumstat input and parameters as
# rule cojo, so results are directly comparable. Reproduces GCTA-COJO's
# single-ancestry stepwise selection but is much faster.
###

rule manc_cojo:
  input:
    rules.download_manc_cojo.output,
    "{outdir}/results/{gwas}/gwas_sumstat/{gwas}.cleaned.finemap.cojo"
  output:
    touch("{outdir}/results/{gwas}/checks/{gwas}_manc_cojo_chr{chr}.done")
  benchmark:
    "{outdir}/benchmarks/manc_cojo_{gwas}_chr{chr}.tsv"
  conda:
    "../envs/ldsc.yaml"
  # 1 thread: Manc-COJO's per-chromosome cost is I/O-bound (reading the reference
  # .bed/.bim); the selection compute is sub-second, so extra threads give no
  # speed-up (measured: 1 thread ~82s vs 4 threads ~99s over 22 chr) and only
  # reserve idle SLURM slots. Passed through as --thread-num {threads}.
  threads: 1
  params:
    population= lambda w: gwas_list_df.loc[gwas_list_df['name'] == "{}".format(w.gwas), 'population'].iloc[0],
    resdir=resdir
  log:
    "{outdir}/logs/manc_cojo-{gwas}-chr{chr}.log"
  shell:
    """
    # Unlike GCTA-COJO, Manc-COJO does NOT abort when the number of selected
    # signals exceeds the LD reference sample size - it continues and resolves
    # collinearity. We therefore flag (but KEEP) a chromosome whose selected-SNP
    # count reaches the reference N (mirroring GCTA's condition, not its drop),
    # so the comparison can see what Manc-COJO does where GCTA-COJO would abort.
    # --thread-num uses the rule's threads; default window/collinearity match GCTA.
    mkdir -p {outdir}/results/{wildcards.gwas}/manc_cojo
    ref={params.resdir}/data/1kg_hgdp/1KG.Phase3.{params.population}.MAF_001.chr{wildcards.chr}
    out={outdir}/results/{wildcards.gwas}/manc_cojo/{wildcards.gwas}_chr{wildcards.chr}
    # Remove any stale per-chr outputs from a prior run (same hazard as rule cojo:
    # .jma.cojo is not a declared output, so a no-signal re-run must not leave an
    # old one behind for process_cojo.R to read).
    rm -f "$out".jma.cojo "$out".cma.cojo "$out".ldr.cojo "$out".badsnps
    sf="$out".manc_cojo.status
    if {params.resdir}/software/manc_cojo/manc_cojo_v1.1.0 \
        --bfile "$ref" \
        --chr {wildcards.chr} \
        --maf 0.01 \
        --cojo-file {outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.finemap.cojo \
        --cojo-slct \
        --cojo-p 5e-8 \
        --thread-num {threads} \
        --out "$out" > {log} 2>&1; then
      jma="$out".jma.cojo
      if [ -f "$jma" ]; then
        n_ref=$(wc -l < "$ref".fam)
        n_sel=$(tail -n +2 "$jma" | wc -l)
        if [ "$n_sel" -ge "$n_ref" ]; then
          echo exceeds_reference_n > "$sf"
          echo "NOTE: Manc-COJO chr{wildcards.chr} selected $n_sel SNPs >= LD reference N ($n_ref); results kept (Manc-COJO resolves collinearity rather than aborting, unlike GCTA-COJO)." >> {log}
        else
          echo ok > "$sf"
        fi
      else
        echo ok > "$sf"
      fi
    else
      exit 1
    fi
    """

rule manc_cojo_all_chr:
    input:
      lambda w: expand("{outdir}/results/{gwas}/checks/{gwas}_manc_cojo_chr{chr}.done", gwas=w.gwas, chr=chromosomes, outdir={outdir})
    output:
      touch("{outdir}/results/{gwas}/checks/manc_cojo_all_chr.done")

###
# Process Manc-COJO results (parameterised process_cojo.R --method manc)
###

rule process_manc_cojo:
  input:
    "{outdir}/results/{gwas}/checks/manc_cojo_all_chr.done",
    rules.download_biomart.output
  output:
    "{outdir}/results/{gwas}/manc_cojo/{gwas}.GW.manc_cojo.clean.csv"
  benchmark:
    "{outdir}/benchmarks/process_manc_cojo_{gwas}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    "{outdir}/logs/process_manc_cojo-{gwas}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/process_cojo.R --method manc --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# QQ plot
###

rule qq_plot:
  resources:
    mem_mb=lambda wildcards, input: max(
      4000,
      int(2000 + (8 * os.path.getsize(input[0]) / 1024**2))
    )
  input:
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.incl_ambig.gz"
  output:
    f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.qq_plot.png"
  benchmark:
    f"{outdir}/benchmarks/qq_plot_{{gwas}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    f"{outdir}/logs/qq_plot-{{gwas}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/plot_qq.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Manhattan plot
###

def _manhattan_inputs(wildcards):
    inputs = {"sumstats": f"{outdir}/results/{wildcards.gwas}/gwas_sumstat/{wildcards.gwas}.cleaned.incl_ambig.gz"}
    if config.get("clump", "F") == "T":
        inputs["clump_csv"] = f"{outdir}/results/{wildcards.gwas}/clump/{wildcards.gwas}.GW.clump.clean.csv"
    return inputs

rule manhattan_plot:
  resources:
    mem_mb=lambda wildcards, input: max(
      6000,
      int(3000 + (12 * os.path.getsize(input.sumstats) / 1024**2))
    )
  input:
    unpack(_manhattan_inputs)
  output:
    unlabelled=f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.manhattan_plot.unlabelled.png",
    labelled=f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.manhattan_plot.labelled.png",
    data=f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.manhattan_data.rds"
  benchmark:
    f"{outdir}/benchmarks/manhattan_plot_{{gwas}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    f"{outdir}/logs/manhattan_plot-{{gwas}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/plot_manhattan.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"

###
# Per-locus locus-plot data (for the viewer's interactive locus plot). Named
# `locus_plots` for historical reasons - it no longer renders static locuszoom
# PNGs (the Shiny app draws locus plots from packaged data); it computes, for
# every clump lead (P < 1e-5), the full windowed per-SNP association (P +
# r^2-to-lead) and a recombination track, so suggestive loci get a dense,
# LD-coloured scatter with recombination like fine-mapped loci.
###

def get_mem_mb_locus(wildcards, input, attempt):
    # Peak memory is driven by the NUMBER of loci (each clump lead loads a
    # windowed per-SNP + LD block), not just the sumstats file size: a large
    # GWAS with many suggestive loci OOM'd at the old 6 GB floor. Scale by both
    # sumstats size and locus count, and attempt-scale so restart-times retries
    # escalate. input.clump_csv is a declared input (present when the job is
    # scheduled), same as input.sumstats.
    size_mb = os.path.getsize(input.sumstats) / 1024**2
    n_loci = max(0, sum(1 for _ in open(input.clump_csv)) - 1)  # minus header
    base = 6000 + 12 * size_mb + 20 * n_loci
    return int(attempt * max(12000, base))

rule locus_plots:
  resources:
    mem_mb=get_mem_mb_locus
  input:
    sumstats=f"{outdir}/results/{{gwas}}/gwas_sumstat/{{gwas}}.cleaned.incl_ambig.gz",
    clump_csv=f"{outdir}/results/{{gwas}}/clump/{{gwas}}.GW.clump.clean.csv",
    recomb_maps=expand(f"{resdir}/data/recomb_maps/chr{{chr}}.interpolated_genetic_map.gz",
                        chr=chromosomes)
  output:
    touch(f"{outdir}/results/{{gwas}}/locus_plots/{{gwas}}.locus_plots.done")
  benchmark:
    f"{outdir}/benchmarks/locus_plots_{{gwas}}.tsv"
  conda:
    "../envs/main.yaml"
  params:
    config_file=config['config_file']
  log:
    f"{outdir}/logs/locus_plots-{{gwas}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/plot_locus_zoom.R --pipeline_dir {workflow.basedir} \
      --gwas {wildcards.gwas} \
      --config_file {params.config_file} > {log} 2>&1"
