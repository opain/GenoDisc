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
