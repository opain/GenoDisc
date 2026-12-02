#!/usr/bin/env python3
"""Tests for the panel registry loader + strict schema validation.

Run: python3 tests/test_panel_registry.py   (from pipeline/)
No pytest dependency - plain asserts, exits non-zero on first failure.
"""
import copy
import os
import sys
import tempfile

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
PIPELINE = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(PIPELINE, "scripts"))

import panel_registry as pr  # noqa: E402

REGISTRY = os.path.join(PIPELINE, "panels", "registry.yaml")


def _write_tmp(entries):
    fh = tempfile.NamedTemporaryFile("w", suffix=".yaml", delete=False)
    yaml.safe_dump(entries, fh)
    fh.close()
    return fh.name


def _expect_error(entries, needle):
    path = _write_tmp(entries)
    try:
        pr.load_registry(path)
    except pr.RegistryError as e:
        assert needle in str(e), f"expected {needle!r} in error, got: {e}"
        return
    finally:
        os.unlink(path)
    raise AssertionError(f"expected RegistryError containing {needle!r}, none raised")


def test_real_registry_loads():
    reg = pr.load_registry(REGISTRY)
    assert len(reg) >= 60, f"expected the full panel set, got {len(reg)}"
    # Invariants the pipeline wiring relies on.
    assert set(pr.dense_fusion_ids(reg)) == {"psychencode", "CMC.BRAIN.HERV"}, \
        pr.dense_fusion_ids(reg)
    non_gene = [e["id"] for e in pr.panels_for_analysis(reg, "TWAS")
                if not e.get("gene_based_downstream", True)]
    assert set(non_gene) == {"CMC.BRAIN.RNASEQ_SPLICING", "CMC.BRAIN.HERV"}, non_gene
    # Every existing panel is EUR at migration time.
    assert {e["ancestry"] for e in reg} == {"EUR"}, {e["ancestry"] for e in reg}
    # ids unique; manifest subset round-trips.
    assert len({e["id"] for e in reg}) == len(reg)
    assert all("sample_size" in m for m in pr.manifest_entries(reg))


def test_rejects_unknown_field():
    reg = yaml.safe_load(open(REGISTRY))
    reg[0]["bogus"] = 1
    _expect_error(reg, "unknown field")


def test_rejects_missing_required():
    reg = yaml.safe_load(open(REGISTRY))
    del reg[0]["sample_size"]
    _expect_error(reg, "missing required")


def test_rejects_bad_vocab():
    for field, val, needle in [
        ("qtl_type", "mRNA", "qtl_type"),
        ("feature_type", "transcript", "feature_type"),
        ("ancestry", "XYZ", "ancestry"),
        ("genome_build", "hg99", "genome_build"),
        ("id_type", "refseq", "id_type"),
    ]:
        reg = yaml.safe_load(open(REGISTRY))
        reg[0][field] = val
        _expect_error(reg, needle)


def test_rejects_multi_ancestry_bad_code():
    reg = yaml.safe_load(open(REGISTRY))
    reg[0]["ancestry"] = "multi:EUR,ZZZ"
    _expect_error(reg, "invalid code")


def test_accepts_multi_ancestry_good():
    reg = yaml.safe_load(open(REGISTRY))
    reg[0]["ancestry"] = "multi:EUR,AFR"
    path = _write_tmp(reg)
    try:
        pr.load_registry(path)   # must not raise
    finally:
        os.unlink(path)


def test_rejects_duplicate_id():
    reg = yaml.safe_load(open(REGISTRY))
    reg.append(copy.deepcopy(reg[0]))
    _expect_error(reg, "duplicate panel id")


def test_rejects_twas_without_ld_density():
    reg = yaml.safe_load(open(REGISTRY))
    tw = next(e for e in reg if "TWAS" in e["analysis"])
    tw.pop("ld_density", None)
    _expect_error(reg, "ld_density")


def test_accepts_valid_ingest_block():
    reg = yaml.safe_load(open(REGISTRY))
    reg[0]["ingest"] = {"adapter": "fusion", "config_flag": "twas_panel_demo"}
    path = _write_tmp(reg)
    try:
        loaded = pr.load_registry(path)
        assert len(pr.adapter_panels(loaded)) == 1
    finally:
        os.unlink(path)


def test_rejects_bad_ingest_adapter():
    reg = yaml.safe_load(open(REGISTRY))
    reg[0]["ingest"] = {"adapter": "predictdb", "config_flag": "x"}  # not implemented
    _expect_error(reg, "ingest.adapter")


def test_rejects_ingest_missing_config_flag():
    reg = yaml.safe_load(open(REGISTRY))
    reg[0]["ingest"] = {"adapter": "fusion"}
    _expect_error(reg, "ingest missing required")


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"PASS {fn.__name__}")
    print(f"\nAll {len(fns)} tests passed.")
