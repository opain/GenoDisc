####
# Framework-driven ingestion of molecular-QTL panels (registry `ingest` block).
####
# A panel with an `ingest` block in panels/registry.yaml is downloaded, verified,
# formatted and QC'd by ONE generic rule per adapter - no bespoke per-dataset
# script. Only the FUSION adapter is implemented. Existing (legacy) panels keep
# their own download/prep rules and carry NO `ingest` block, so these rules never
# apply to them (the wildcard is constrained to the registry's adapter ids, which
# is empty until a panel opts in).
#
# A registry entry drives everything:
#   source.url / source.md5           -> download + checksum
#   split.filter.feature_type         -> declarative HERV/gene split (adapter)
#   sample_size / id_type / ancestry  -> canonical .pos + QC
# See scripts/adapters/fusion_adapter.R and scripts/panel_qc.R.

import re as _re

_FUSION_ADAPTER_BY_ID = {
    e['id']: e for e in _panel_registry.adapter_panels(PANEL_REGISTRY)
    if e['ingest']['adapter'] == 'fusion'
}

def _fusion_ingest_params(w):
    e = _FUSION_ADAPTER_BY_ID[w.id]
    src = e['source']
    ft = ((e.get('split') or {}).get('filter') or {}).get('feature_type', 'all')
    dens = 'fusion' if e.get('ld_density') == 'dense' else 'hm3'
    return {
        'url': src['url'],
        'md5': src.get('md5', ''),
        'n': e['sample_size'],
        'feature_type': ft,
        'id_type': e['id_type'],
        'ancestry': e['ancestry'],
        'build': e['genome_build'],
        'ld_prefix': f"{resdir}/data/1kg_hgdp/1KG.Phase3.{e['ancestry']}.MAF_001.{dens}.chr",
    }

rule prep_registry_fusion_panel:
  # Constrain to the registry's FUSION-adapter ids so this never shadows the GTEx
  # / non-GTEx / bespoke panel rules. 'a^' is an impossible regex when none opt in.
  wildcard_constraints:
    id = "|".join(_re.escape(x) for x in REGISTRY_FUSION_ADAPTER_IDS) if REGISTRY_FUSION_ADAPTER_IDS else r"a^"
  output:
    pos = f"{resdir}/data/fusion_snp_weights/{{id}}/{{id}}.pos",
    qc  = f"{resdir}/data/fusion_snp_weights/{{id}}/{{id}}.qc.json"
  params:
    p = _fusion_ingest_params,
    d = f"{resdir}/data/fusion_snp_weights/{{id}}",
    resdir = resdir
  benchmark:
    f"{resdir}/benchmarks/prep_registry_fusion_panel_{{id}}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/prep_registry_fusion_panel_{{id}}.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.d}; t={params.d}/dl.archive; "
    "curl -fsSL '{params.p[url]}' -o $t; "
    "if [ -n '{params.p[md5]}' ]; then echo '{params.p[md5]}  '$t | md5sum -c -; fi; "
    "tar xf $t -C {params.d}; rm -f $t; "
    "Rscript --vanilla {workflow.basedir}/scripts/adapters/fusion_adapter.R "
    "--panel_dir {params.d} --panel {wildcards.id} --n {params.p[n]} "
    "--feature_type {params.p[feature_type]} --id_type {params.p[id_type]} "
    "--resdir {params.resdir}; "
    "Rscript --vanilla {workflow.basedir}/scripts/panel_qc.R "
    "--panel_dir {params.d} --panel {wildcards.id} --ancestry {params.p[ancestry]} "
    "--feature_type {params.p[feature_type]} --id_type {params.p[id_type]} "
    "--genome_build {params.p[build]} --declared_n {params.p[n]} "
    "--ld_ref_prefix {params.p[ld_prefix]}) > {log} 2>&1"

####
# Framework-driven SMR panels built from QTL summary statistics
# (registry ingest.adapter == qtl_sumstats_besd)
####
# fetch (download + md5 + split by chromosome; temp) -> per-chromosome adapter
# (scripts/adapters/qtl_sumstats_besd.R: columns, N filter, pos+alleles -> rsID,
# frequency, GENCODE probe annotation, `smr --qfile --make-besd`) -> QC report.
# Every dataset-specific choice is in the entry's ingest.qtl block. Output:
#   {resdir}/data/smr_panels/{id}/{id}.chr{1..22}.{besd,esi,epi} + {id}.qc.json
# The raw downloads and per-chromosome splits are deleted once used: only the
# BESD stays in resdir (never packaged; results bundles carry SMR results only).

_SMR_ADAPTER_BY_ID = {e['id']: e for e in _panel_registry.smr_adapter_panels(PANEL_REGISTRY)}
_REGISTRY_GENCODE = _panel_registry.gencode_versions(PANEL_REGISTRY)

def _smr_id_regex():
    return "|".join(_re.escape(x) for x in REGISTRY_SMR_ADAPTER_IDS) if REGISTRY_SMR_ADAPTER_IDS else r"a^"

def _smr_gencode(w):
    v = _SMR_ADAPTER_BY_ID[w.id]['ingest']['qtl']['probe_annotation']['version']
    return f"{resdir}/data/gencode/gencode.v{v}.genes.tsv.gz"

rule download_gencode_genes:
  # Gene records of a pinned GENCODE release -> TSS table for SMR probe annotation.
  # TSS = start on +, end on -. Versions + GTF md5s come from the registry.
  wildcard_constraints:
    version = "|".join(str(v) for v in _REGISTRY_GENCODE) if _REGISTRY_GENCODE else r"a^"
  output:
    f"{resdir}/data/gencode/gencode.v{{version}}.genes.tsv.gz"
  params:
    md5 = lambda w: _REGISTRY_GENCODE[int(w.version)],
    d = f"{resdir}/data/gencode"
  benchmark:
    f"{resdir}/benchmarks/download_gencode_genes_v{{version}}.tsv"
  log:
    f"{resdir}/logs/download_gencode_genes_v{{version}}.log"
  shell:
    "(set -eo pipefail; mkdir -p {params.d}; t={params.d}/gencode.v{wildcards.version}.gtf.gz; "
    "curl -fsSL --retry 5 https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_{wildcards.version}/gencode.v{wildcards.version}.annotation.gtf.gz -o $t; "
    "echo '{params.md5}  '$t | md5sum -c -; "
    "zcat $t | awk -F'\\t' 'BEGIN{{OFS=\"\\t\"; print \"gene_id\",\"gene_id_nover\",\"chr\",\"start\",\"end\",\"strand\",\"tss\",\"gene_name\"}} "
    "$3==\"gene\" && $9 !~ /_PAR_Y/ {{ match($9, /gene_id \"[^\"]+\"/); id=substr($9, RSTART+9, RLENGTH-10); "
    "match($9, /gene_name \"[^\"]+\"/); nm=substr($9, RSTART+11, RLENGTH-12); nv=id; sub(/\\..*/, \"\", nv); "
    "c=$1; sub(/^chr/, \"\", c); print id, nv, c, $4, $5, $7, ($7==\"+\" ? $4 : $5), nm }}' | gzip > {output}; "
    "rm -f $t) > {log} 2>&1"

rule fetch_registry_smr_panel:
  wildcard_constraints:
    id = _smr_id_regex()
  output:
    raw = temp(expand(f"{resdir}/data/smr_panels/{{{{id}}}}/_raw/chr{{c}}.tsv.gz", c=range(1, 23))),
    egenes = temp(f"{resdir}/data/smr_panels/{{id}}/_raw/egenes.tsv.gz"),
    stats = f"{resdir}/data/smr_panels/{{id}}/_qc/fetch_stats.json"
  params:
    d = f"{resdir}/data/smr_panels/{{id}}/_raw",
    registry = os.path.join(workflow.basedir, 'panels', 'registry.yaml')
  resources:
    mem_mb = 4000,
    runtime = 720
  benchmark:
    f"{resdir}/benchmarks/fetch_registry_smr_panel_{{id}}.tsv"
  log:
    f"{resdir}/logs/fetch_registry_smr_panel_{{id}}.log"
  shell:
    "(set -eo pipefail; python3 {workflow.basedir}/scripts/adapters/qtl_fetch.py "
    "--registry {params.registry} --panel {wildcards.id} --outdir {params.d}; "
    "mv {params.d}/fetch_stats.json {output.stats}) > {log} 2>&1"

def _mem_smr_build(wildcards, attempt):
    return attempt * 24000

rule build_registry_smr_panel_chr:
  wildcard_constraints:
    id = _smr_id_regex()
  input:
    raw = f"{resdir}/data/smr_panels/{{id}}/_raw/chr{{chr}}.tsv.gz",
    gencode = _smr_gencode,
    ref = rules.prep_1kg.output,
    smr = rules.download_smr.output
  output:
    besd = f"{resdir}/data/smr_panels/{{id}}/{{id}}.chr{{chr}}.besd",
    esi = f"{resdir}/data/smr_panels/{{id}}/{{id}}.chr{{chr}}.esi",
    epi = f"{resdir}/data/smr_panels/{{id}}/{{id}}.chr{{chr}}.epi",
    qc = f"{resdir}/data/smr_panels/{{id}}/_qc/chr{{chr}}.json",
    top = f"{resdir}/data/smr_panels/{{id}}/_qc/chr{{chr}}.top.tsv"
  params:
    registry = os.path.join(workflow.basedir, 'panels', 'registry.yaml'),
    resdir = resdir
  resources:
    mem_mb = _mem_smr_build,
    runtime = 180
  benchmark:
    f"{resdir}/benchmarks/build_registry_smr_panel_{{id}}_chr{{chr}}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/build_registry_smr_panel_{{id}}_chr{{chr}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/adapters/qtl_sumstats_besd.R "
    "--pipeline_dir {workflow.basedir} --registry {params.registry} --panel {wildcards.id} "
    "--chr {wildcards.chr} --raw {input.raw} --gencode {input.gencode} "
    "--ref_rds {params.resdir}/data/1kg_hgdp/1KG.Phase3.MAF_001.chr{wildcards.chr}.rds "
    "--smr {params.resdir}/software/smr/smr_linux_x86_64 "
    "--out_prefix {params.resdir}/data/smr_panels/{wildcards.id}/{wildcards.id}.chr{wildcards.chr} "
    "--qc_prefix {params.resdir}/data/smr_panels/{wildcards.id}/_qc/chr{wildcards.chr} > {log} 2>&1"

rule qc_registry_smr_panel:
  wildcard_constraints:
    id = _smr_id_regex()
  input:
    besd = expand(f"{resdir}/data/smr_panels/{{{{id}}}}/{{{{id}}}}.chr{{c}}.besd", c=range(1, 23)),
    qc = expand(f"{resdir}/data/smr_panels/{{{{id}}}}/_qc/chr{{c}}.json", c=range(1, 23)),
    egenes = f"{resdir}/data/smr_panels/{{id}}/_raw/egenes.tsv.gz",
    stats = f"{resdir}/data/smr_panels/{{id}}/_qc/fetch_stats.json"
  output:
    f"{resdir}/data/smr_panels/{{id}}/{{id}}.qc.json"
  params:
    registry = os.path.join(workflow.basedir, 'panels', 'registry.yaml'),
    qc_dir = f"{resdir}/data/smr_panels/{{id}}/_qc"
  benchmark:
    f"{resdir}/benchmarks/qc_registry_smr_panel_{{id}}.tsv"
  conda:
    "../envs/main.yaml"
  log:
    f"{resdir}/logs/qc_registry_smr_panel_{{id}}.log"
  shell:
    "Rscript --vanilla {workflow.basedir}/scripts/panel_qc_smr.R --pipeline_dir {workflow.basedir} "
    "--registry {params.registry} --panel {wildcards.id} --qc_dir {params.qc_dir} "
    "--egenes {input.egenes} --fetch_stats {input.stats} --out {output} > {log} 2>&1"
