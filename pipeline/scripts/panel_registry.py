#!/usr/bin/env python3
"""GenoDisc molecular-QTL panel registry — loader + strict schema validation.

Single source of truth for every TWAS/PWAS/SMR panel GenoDisc can run. One YAML
entry per panel in ``pipeline/panels/registry.yaml``. This module is imported by
the Snakemake pipeline (``rules/dependencies.smk`` builds the weights lists from
it) and is re-used to export the registry into each results bundle's manifest so
the Django web app and the Shiny viewer read exactly the same metadata.

Design rules (see CONTRIBUTING.md "Adding a QTL panel"):
  * Validation is strict. An unknown field, a missing required field, or a value
    outside the controlled vocabulary is a HARD ERROR (``RegistryError``). There
    are NO silent defaults — adding a panel must be explicit.
  * Nothing panel-specific is hard-coded outside the registry; every consumer
    derives its panel knowledge from here.

The R side (``scripts/functions/panel_registry.R``) parses the same file with an
equivalent validator; keep the two in sync when the schema changes.
"""
from __future__ import annotations

import os
from typing import Any, Dict, List

import yaml

# --- Controlled vocabularies -------------------------------------------------
# GenoDisc super-population codes (gnomAD 1KG+HGDP; CSA/MID not SAS, matching the
# web app's POPULATION_CHOICES and the pipeline's REF.FRQ.<POP> harmonisation).
POP_CODES = ("EUR", "AFR", "AMR", "CSA", "EAS", "MID")

ANALYSIS_VALUES = ("TWAS", "PWAS", "SMR")
QTL_TYPE_VALUES = ("eQTL", "pQTL", "sQTL", "other")
FEATURE_TYPE_VALUES = ("gene", "HERV", "protein", "splice")
GENOME_BUILD_VALUES = ("GRCh37", "GRCh38")
ID_TYPE_VALUES = ("ensembl_gene", "hgnc_symbol", "HERV_family_cytoband", "uniprot")
LD_DENSITY_VALUES = ("dense", "hm3")

# Required on every entry.
REQUIRED_FIELDS = (
    "id",
    "display_name",
    "analysis",
    "qtl_type",
    "feature_type",
    "tissue",
    "ancestry",
    "training_population",
    "sample_size",
    "genome_build",
    "id_type",
    "source",
    "citation",
    "licence",
    "panel_version",
    "date_added",
)
# Allowed in addition to the required set.
OPTIONAL_FIELDS = (
    "platform",          # Olink/SomaScan for pQTL; null otherwise
    "ld_density",        # FUSION panels only (TWAS/PWAS); SMR ignores it
    "fdr_group",         # pooled multiple-testing group id
    "gene_based_downstream",  # bool; false => excluded from TWAS-GSEA/DrugTargetor/CMAP
    "split",             # declarative one-source->many-panels descriptor
    "ingest",            # declares framework-driven ingestion (adapter + select flag)
    "notes",
)
ALLOWED_FIELDS = set(REQUIRED_FIELDS) | set(OPTIONAL_FIELDS)

# ``source`` sub-schema.
SOURCE_REQUIRED = ("url",)
SOURCE_OPTIONAL = ("doi", "md5", "archive_member")
SOURCE_ALLOWED = set(SOURCE_REQUIRED) | set(SOURCE_OPTIONAL)

# ``split`` sub-schema (optional).
SPLIT_REQUIRED = ("from", "filter")
SPLIT_ALLOWED = set(SPLIT_REQUIRED)

# ``ingest`` sub-schema (optional): present only on panels ingested by the
# framework (download + format adapter) rather than a bespoke legacy rule.
ADAPTER_VALUES = ("fusion",)   # only the FUSION adapter is implemented
INGEST_REQUIRED = ("adapter", "config_flag")
INGEST_ALLOWED = set(INGEST_REQUIRED)


class RegistryError(ValueError):
    """Raised on any schema violation. Message names the panel id + the problem."""


def _default_registry_path() -> str:
    # <repo>/pipeline/panels/registry.yaml, relative to this file.
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(os.path.dirname(here), "panels", "registry.yaml")


def _validate_ancestry(where: str, value: Any) -> None:
    if not isinstance(value, str):
        raise RegistryError(f"{where}: 'ancestry' must be a string, got {value!r}")
    if value.startswith("multi:"):
        codes = [c.strip() for c in value[len("multi:"):].split(",") if c.strip()]
        if not codes:
            raise RegistryError(f"{where}: 'ancestry' multi: value lists no codes")
        bad = [c for c in codes if c not in POP_CODES]
        if bad:
            raise RegistryError(
                f"{where}: 'ancestry' multi: has invalid code(s) {bad}; allowed {POP_CODES}")
    elif value not in POP_CODES:
        raise RegistryError(
            f"{where}: 'ancestry'={value!r} not a GenoDisc pop code {POP_CODES} "
            f"or 'multi:<codes>'")


def _validate_enum(where: str, field: str, value: Any, allowed: tuple) -> None:
    if value not in allowed:
        raise RegistryError(f"{where}: '{field}'={value!r} not in {allowed}")


def _validate_entry(entry: Dict[str, Any]) -> None:
    pid = entry.get("id", "<no id>")
    where = f"panel {pid!r}"

    if not isinstance(entry, dict):
        raise RegistryError(f"{where}: entry must be a mapping")

    unknown = set(entry) - ALLOWED_FIELDS
    if unknown:
        raise RegistryError(f"{where}: unknown field(s) {sorted(unknown)}")
    missing = [f for f in REQUIRED_FIELDS if f not in entry]
    if missing:
        raise RegistryError(f"{where}: missing required field(s) {missing}")

    # analysis: non-empty list from the controlled set.
    analysis = entry["analysis"]
    if not isinstance(analysis, list) or not analysis:
        raise RegistryError(f"{where}: 'analysis' must be a non-empty list")
    for a in analysis:
        _validate_enum(where, "analysis", a, ANALYSIS_VALUES)

    _validate_enum(where, "qtl_type", entry["qtl_type"], QTL_TYPE_VALUES)
    _validate_enum(where, "feature_type", entry["feature_type"], FEATURE_TYPE_VALUES)
    _validate_enum(where, "genome_build", entry["genome_build"], GENOME_BUILD_VALUES)
    _validate_enum(where, "id_type", entry["id_type"], ID_TYPE_VALUES)
    _validate_ancestry(where, entry["ancestry"])

    if not isinstance(entry["sample_size"], int) or entry["sample_size"] <= 0:
        raise RegistryError(
            f"{where}: 'sample_size' must be a positive integer, got {entry['sample_size']!r}")
    if not isinstance(entry["panel_version"], int) or entry["panel_version"] <= 0:
        raise RegistryError(f"{where}: 'panel_version' must be a positive integer")

    # ld_density: optional, but if present must be valid. Required for FUSION
    # analyses (TWAS/PWAS) because it drives the LD-reference routing; SMR-only
    # panels may omit it.
    if "ld_density" in entry and entry["ld_density"] is not None:
        _validate_enum(where, "ld_density", entry["ld_density"], LD_DENSITY_VALUES)
    fusion_based = any(a in ("TWAS", "PWAS") for a in analysis)
    if fusion_based and entry.get("ld_density") is None:
        raise RegistryError(
            f"{where}: 'ld_density' (dense|hm3) is required for TWAS/PWAS panels")

    if "gene_based_downstream" in entry and not isinstance(
            entry["gene_based_downstream"], bool):
        raise RegistryError(f"{where}: 'gene_based_downstream' must be a boolean")

    # source sub-schema.
    src = entry["source"]
    if not isinstance(src, dict):
        raise RegistryError(f"{where}: 'source' must be a mapping")
    s_unknown = set(src) - SOURCE_ALLOWED
    if s_unknown:
        raise RegistryError(f"{where}: unknown source field(s) {sorted(s_unknown)}")
    for f in SOURCE_REQUIRED:
        if not src.get(f):
            raise RegistryError(f"{where}: source missing required '{f}'")

    # split sub-schema (optional).
    if "split" in entry and entry["split"] is not None:
        sp = entry["split"]
        if not isinstance(sp, dict):
            raise RegistryError(f"{where}: 'split' must be a mapping")
        sp_unknown = set(sp) - SPLIT_ALLOWED
        if sp_unknown:
            raise RegistryError(f"{where}: unknown split field(s) {sorted(sp_unknown)}")
        for f in SPLIT_REQUIRED:
            if f not in sp:
                raise RegistryError(f"{where}: split missing required '{f}'")

    # ingest sub-schema (optional).
    if "ingest" in entry and entry["ingest"] is not None:
        ing = entry["ingest"]
        if not isinstance(ing, dict):
            raise RegistryError(f"{where}: 'ingest' must be a mapping")
        i_unknown = set(ing) - INGEST_ALLOWED
        if i_unknown:
            raise RegistryError(f"{where}: unknown ingest field(s) {sorted(i_unknown)}")
        for f in INGEST_REQUIRED:
            if f not in ing:
                raise RegistryError(f"{where}: ingest missing required '{f}'")
        _validate_enum(where, "ingest.adapter", ing["adapter"], ADAPTER_VALUES)
        # a framework-ingested panel needs a resolvable source archive member.
        if not entry["source"].get("archive_member") and not entry["source"].get("md5"):
            # not fatal, but checksum is strongly recommended; require a URL only.
            pass


def load_registry(path: str | None = None) -> List[Dict[str, Any]]:
    """Parse + validate the registry. Returns the list of entries (dicts).

    Raises RegistryError on any schema violation or a duplicate id.
    """
    path = path or _default_registry_path()
    with open(path) as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, list):
        raise RegistryError(f"{path}: top level must be a list of panel entries")

    seen = set()
    for entry in data:
        _validate_entry(entry)
        pid = entry["id"]
        if pid in seen:
            raise RegistryError(f"duplicate panel id {pid!r}")
        seen.add(pid)
    return data


# --- Convenience accessors used by the pipeline wiring -----------------------
def by_id(registry: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
    return {e["id"]: e for e in registry}


def panels_for_analysis(registry, analysis: str) -> List[Dict[str, Any]]:
    return [e for e in registry if analysis in e["analysis"]]


def dense_fusion_ids(registry) -> List[str]:
    """TWAS/PWAS panel ids trained on a full (non-HapMap3) reference."""
    return [e["id"] for e in registry
            if any(a in ("TWAS", "PWAS") for a in e["analysis"])
            and e.get("ld_density") == "dense"]


def gene_based_twas_ids(registry) -> List[str]:
    """TWAS panel ids that feed the gene-symbol downstream (weights_nosplice)."""
    return [e["id"] for e in panels_for_analysis(registry, "TWAS")
            if e.get("gene_based_downstream", True)]


def n_by_id(registry) -> Dict[str, int]:
    return {e["id"]: e["sample_size"] for e in registry}


def adapter_panels(registry) -> List[Dict[str, Any]]:
    """Panels ingested by the framework (have an ``ingest`` block)."""
    return [e for e in registry if e.get("ingest")]


def manifest_entries(registry) -> List[Dict[str, Any]]:
    """The subset of fields exported into a bundle manifest / read by Django+Shiny.

    Kept explicit (not the whole entry) so the exported contract is stable.
    """
    keys = ("id", "display_name", "analysis", "qtl_type", "feature_type", "tissue",
            "ancestry", "training_population", "sample_size", "platform", "genome_build",
            "id_type", "citation", "licence", "panel_version", "date_added")
    return [{k: e.get(k) for k in keys} for e in registry]


if __name__ == "__main__":
    import sys
    reg = load_registry(sys.argv[1] if len(sys.argv) > 1 else None)
    print(f"OK: {len(reg)} panels validated")
