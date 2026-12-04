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
    assert set(pr.dense_fusion_ids(reg)) == {"psychencode", "CMC.BRAIN.HERV",
                                             "CMC.BRAIN.HERV.AFR", "CMC.BRAIN.RNASEQ.AFR"}, \
        pr.dense_fusion_ids(reg)
    non_gene = [e["id"] for e in pr.panels_for_analysis(reg, "TWAS")
                if not e.get("gene_based_downstream", True)]
    assert set(non_gene) == {"CMC.BRAIN.RNASEQ_SPLICING", "CMC.BRAIN.HERV",
                             "CMC.BRAIN.HERV.AFR"}, non_gene
    # Every legacy (non-framework-ingested) panel is EUR.
    assert {e["ancestry"] for e in reg if not e.get("ingest")} == {"EUR"}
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


def test_sample_size_by_analysis():
    reg = pr.load_registry(REGISTRY)
    pe = pr.by_id(reg)["psychencode"]
    assert pr.sample_size_for(pe, "TWAS") == 1321
    assert pr.sample_size_for(pe, "SMR") == 1387
    assert pr.sample_size_for(pr.by_id(reg)["eqtlgen"], "SMR") == 31684
    raw = yaml.safe_load(open(REGISTRY))
    e = next(x for x in raw if x["id"] == "psychencode")
    e["sample_size_by_analysis"] = {"PWAS": 10}
    _expect_error(raw, "not in this panel's analysis")
    e["sample_size_by_analysis"] = {"SMR": 0}
    _expect_error(raw, "must be a positive integer")


def test_accepts_valid_ingest_block():
    reg = yaml.safe_load(open(REGISTRY))
    reg[0]["ingest"] = {"adapter": "fusion", "config_flag": "twas_panel_demo"}
    path = _write_tmp(reg)
    try:
        loaded = pr.load_registry(path)
        assert reg[0]["id"] in {e["id"] for e in pr.adapter_panels(loaded)}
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


# --- ingest.qtl (adapter qtl_sumstats_besd) -----------------------------------
def _qtl_entry(reg):
    return next(e for e in reg if e["id"] == "sabr_blood_afr")


def _expect_qtl_error(mutate, needle):
    reg = yaml.safe_load(open(REGISTRY))
    mutate(_qtl_entry(reg))
    _expect_error(reg, needle)


def test_smr_adapter_panel_loads():
    reg = pr.load_registry(REGISTRY)
    assert "sabr_blood_afr" in {e["id"] for e in pr.smr_adapter_panels(reg)}
    assert pr.gencode_versions(reg)[34] == "53901912df1002aae5a173cb505399d7"


def test_qtl_requires_block_and_smr():
    _expect_qtl_error(lambda e: e["ingest"].pop("qtl"), "requires an ingest.qtl block")
    _expect_qtl_error(lambda e: e.update(analysis=["TWAS"], ld_density="hm3"), "must include SMR")


def test_qtl_rejects_unknown_and_missing():
    _expect_qtl_error(lambda e: e["ingest"]["qtl"].__setitem__("bogus", 1), "unknown field")
    _expect_qtl_error(lambda e: e["ingest"]["qtl"].pop("egenes"), "missing required")
    _expect_qtl_error(lambda e: e["ingest"]["qtl"]["columns"].pop("se"), "columns missing required")
    _expect_qtl_error(lambda e: e["ingest"]["qtl"]["columns"].__setitem__("n", "N"), "unknown columns")


def test_qtl_other_allele_xor_alleles():
    _expect_qtl_error(lambda e: e["ingest"]["qtl"]["columns"].pop("other_allele"), "exactly one of")
    _expect_qtl_error(lambda e: e["ingest"]["qtl"]["columns"].__setitem__("alleles", "A"), "exactly one of")


def test_qtl_freq_rules():
    _expect_qtl_error(lambda e: e["ingest"]["qtl"].__setitem__("freq", "guess"), "freq")
    _expect_qtl_error(lambda e: e["ingest"]["qtl"].__setitem__("freq", "column"), "requires columns.eaf")
    _expect_qtl_error(lambda e: e.__setitem__("ancestry", "multi:AFR,EUR"), "single reference population")


def test_qtl_checksums_required():
    _expect_qtl_error(lambda e: e["ingest"]["qtl"]["files"][0].pop("md5"), "no md5")
    _expect_qtl_error(lambda e: e["ingest"]["qtl"]["egenes"].pop("md5"), "no md5")


def test_qtl_n_filter_rules():
    def needs_col(e):
        e["ingest"]["qtl"]["n_filter"] = {"min_fraction_of_max": 0.5}
    _expect_qtl_error(needs_col, "requires columns.sample_size")

    def bad_frac(e):
        e["ingest"]["qtl"]["columns"]["sample_size"] = "N"
        e["ingest"]["qtl"]["n_filter"] = {"min_fraction_of_max": 1.5}
    _expect_qtl_error(bad_frac, "(0, 1]")


def test_qtl_block_only_for_its_adapter():
    reg = yaml.safe_load(open(REGISTRY))
    fus = next(e for e in reg if (e.get("ingest") or {}).get("adapter") == "fusion")
    fus["ingest"]["qtl"] = _qtl_entry(reg)["ingest"]["qtl"]
    _expect_error(reg, "only valid with adapter qtl_sumstats_besd")


def test_ancestry_match_mirrors_r():
    assert pr.ancestry_match("AFR", "AFR") == "match"
    assert pr.ancestry_match("eur", "AFR") == "mismatch"
    assert pr.ancestry_match("EAS", "multi:EUR,EAS") == "match"
    assert pr.ancestry_match("AFR", "multi:EUR,EAS") == "mismatch"
    assert pr.ancestry_match("", "AFR") == "unknown"


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"PASS {fn.__name__}")
    print(f"\nAll {len(fns)} tests passed.")
