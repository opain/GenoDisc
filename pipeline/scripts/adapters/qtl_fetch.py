#!/usr/bin/env python3
"""Fetch + checksum + split-by-chromosome for a qtl_sumstats_besd registry panel.

Stage 1 of the generic "QTL summary statistics -> SMR BESD" adapter. Driven
entirely by the panel's registry entry (ingest.qtl); nothing dataset-specific
lives here:

  * every ``files`` url is downloaded (``{chr}`` expands to 1..22) and its md5
    verified - pinned per file, or looked up by basename in ``md5_manifest``,
    whose own md5 is pinned;
  * rows of all files are streamed into ``<outdir>/chr<c>.tsv.gz`` (header
    kept) by the ``columns.chr`` value ('chr' prefix stripped; non-autosomal
    rows dropped and counted), so stage 2 (qtl_sumstats_besd.R) builds each
    chromosome independently whatever the source layout (one file, per-chr
    files, any sort order);
  * the eGenes/top-effects file is fetched + verified to ``<outdir>/egenes.tsv.gz``;
  * downloads are deleted as soon as they are split (licence: never keep or
    expose more raw QTL data than the build needs; the split files are Snakemake
    temp() outputs and are removed once the BESD is built).

Usage: qtl_fetch.py --registry <registry.yaml> --panel <id> --outdir <dir>
"""
import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import urllib.parse

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import panel_registry  # noqa: E402

AUTOSOMES = [str(c) for c in range(1, 23)]


def _download(url, dest):
    subprocess.run(["curl", "-fsSL", "--retry", "5", "--retry-delay", "30",
                    "--connect-timeout", "60", "-o", dest, url], check=True)


def _md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def _verify(path, expected, label):
    got = _md5(path)
    if got != expected:
        raise SystemExit(f"md5 mismatch for {label}: expected {expected}, got {got}")


def _basename(url):
    return os.path.basename(urllib.parse.urlparse(url).path)


def _open_text(path):
    # gzip.open reads plain gzip and BGZF (multi-member) alike; fall back to text.
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "rt")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--registry", required=True)
    ap.add_argument("--panel", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()

    entry = panel_registry.by_id(panel_registry.load_registry(a.registry))[a.panel]
    q = entry["ingest"]["qtl"]
    os.makedirs(a.outdir, exist_ok=True)
    dl = os.path.join(a.outdir, "_dl")
    os.makedirs(dl, exist_ok=True)
    try:
        _fetch(q, a.outdir, dl)
    finally:
        # Raw downloads never outlive this step, on success or failure.
        shutil.rmtree(dl, ignore_errors=True)


def _fetch(q, outdir, dl):
    manifest = {}
    if q.get("md5_manifest"):
        mpath = os.path.join(dl, "md5_manifest.txt")
        _download(q["md5_manifest"]["url"], mpath)
        _verify(mpath, q["md5_manifest"]["md5"], "md5_manifest")
        with open(mpath) as fh:
            for line in fh:
                parts = line.split()
                if len(parts) == 2:
                    manifest[os.path.basename(parts[1])] = parts[0]

    def expected_md5(url, pinned):
        if pinned:
            return pinned
        name = _basename(url)
        if name not in manifest:
            raise SystemExit(f"{name} is not listed in the md5 manifest")
        return manifest[name]

    files = []
    for f in q["files"]:
        if "{chr}" in f["url"]:
            files += [(f["url"].replace("{chr}", c), None) for c in AUTOSOMES]
        else:
            files.append((f["url"], f.get("md5")))

    chr_col = q["columns"]["chr"]
    outs, header, stats = {}, None, {"files": 0, "rows": 0, "rows_non_autosomal": 0}
    try:
        for url, pinned in files:
            path = os.path.join(dl, "src_" + _basename(url))
            _download(url, path)
            _verify(path, expected_md5(url, pinned), _basename(url))
            with _open_text(path) as fh:
                hdr = fh.readline().rstrip("\n")
                cols = hdr.split("\t")
                if chr_col not in cols:
                    raise SystemExit(f"{_basename(url)}: chr column {chr_col!r} not in header {cols}")
                if header is None:
                    header = hdr
                elif hdr != header:
                    raise SystemExit(f"{_basename(url)}: header differs from the first file")
                ci = cols.index(chr_col)
                for line in fh:
                    stats["rows"] += 1
                    c = line.split("\t", ci + 1)[ci]
                    if c.startswith("chr"):
                        c = c[3:]
                    if c not in AUTOSOMES:
                        stats["rows_non_autosomal"] += 1
                        continue
                    o = outs.get(c)
                    if o is None:
                        o = outs[c] = gzip.open(
                            os.path.join(outdir, f"chr{c}.tsv.gz"), "wt", compresslevel=1)
                        o.write(header + "\n")
                    o.write(line)
            os.remove(path)
            stats["files"] += 1
    finally:
        for o in outs.values():
            o.close()

    # Every autosome gets a file (header-only if the source has no rows there),
    # so the per-chromosome build always has its declared input.
    for c in AUTOSOMES:
        p = os.path.join(outdir, f"chr{c}.tsv.gz")
        if not os.path.exists(p):
            with gzip.open(p, "wt", compresslevel=1) as o:
                o.write(header + "\n")

    eg = q["egenes"]
    epath = os.path.join(dl, "egenes_src")
    _download(eg["url"], epath)
    _verify(epath, expected_md5(eg["url"], eg.get("md5")), "egenes")
    with _open_text(epath) as src, gzip.open(os.path.join(outdir, "egenes.tsv.gz"), "wt") as dst:
        for line in src:
            dst.write(line)
    os.remove(epath)

    with open(os.path.join(outdir, "fetch_stats.json"), "w") as fh:
        json.dump(stats, fh, indent=1)
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
