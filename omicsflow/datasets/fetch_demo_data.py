#!/usr/bin/env python3
"""Fetch the public mouse test data that nf-core/differentialabundance 2.0.0 uses in its `test` profile.

The four files are the ones referenced by `conf/testdata/rnaseq.config` of the pipeline, minus the
ones this project does not need (the spoofed feature lengths and the 27.8 MB GTF are only used by
the pipeline itself). Both source branches are pinned to a commit, so a regenerated registry can be
compared against an older one.

Every file is tried from raw.githubusercontent.com first and from the jsDelivr CDN as a fallback.
`demo_registry.json` records the sha256 and byte count of every file plus every download attempt.
The script only reads its own downloaded files; run it with `python3 -I`.

usage: fetch_demo_data.py [outdir]      (default: <this directory>/demo)
"""

import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO = "nf-core/test-datasets"
RAW = "https://raw.githubusercontent.com/{repo}/{ref}/{path}"
MIRROR = "https://cdn.jsdelivr.net/gh/{repo}@{ref}/{path}"
UA = {"User-Agent": "omicsflow-fetch-demo-data"}

# nf-core/differentialabundance 2.0.0, conf/testdata/rnaseq.config
REF_MODULES = "5c30c7272b4e3483236e6d5ab3afeb2d457ed0b0"          # heads/modules, 2026-12-10
REF_DA = "96f0de878b5a5758e0ab5d0a461a6a00c5bf24f3"                # heads/differentialabundance, 2026-05-14

FILES = [
    ("observations", REF_MODULES, "data/genomics/mus_musculus/rnaseq_expression/SRP254919.samplesheet.csv",
     "SRP254919.samplesheet.csv"),
    ("matrix", REF_MODULES, "data/genomics/mus_musculus/rnaseq_expression/SRP254919.salmon.merged.gene_counts.top1000cov.tsv",
     "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"),
    ("gene_sets", REF_MODULES, "data/genomics/mus_musculus/gene_set_analysis/mh.all.v2022.1.Mm.symbols.gmt",
     "mh.all.v2022.1.Mm.symbols.gmt"),
    ("contrasts", REF_DA, "testdata/SRP254919.contrasts.yaml", "SRP254919.contrasts.yaml"),
]


def http_get(url, timeout=40):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as response:
        return response.read()


def fetch(path, ref, dest, attempts_log):
    """Download `path` at commit `ref` into `dest`; return (sha256, bytes, source_used)."""
    urls = [("raw.githubusercontent.com", RAW)] * 2 + [("cdn.jsdelivr.net", MIRROR)] * 3
    last = None
    for source, template in urls:
        url = template.format(repo=REPO, ref=ref, path=path)
        started = time.time()
        try:
            data = http_get(url)
            if not data:
                raise ValueError("empty body")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            attempts_log.append({"path": path, "source": source, "ok": True,
                                 "seconds": round(time.time() - started, 2)})
            return hashlib.sha256(data).hexdigest(), len(data), source
        except Exception as exc:  # noqa: BLE001 - any failure means "try the next mirror"
            attempts_log.append({"path": path, "source": source, "ok": False,
                                 "seconds": round(time.time() - started, 2),
                                 "error": f"{type(exc).__name__}: {str(exc)[:120]}"})
            last = exc
            time.sleep(1)
    raise RuntimeError(f"could not download {path}: {last}")


def main(outdir):
    out = Path(outdir)
    files = {}
    attempts = []
    for role, ref, rel, name in FILES:
        sha, size, source = fetch(rel, ref, out / name, attempts)
        files[name] = {"role": role, "ref": ref, "path": rel, "sha256": sha, "bytes": size,
                       "source_used": source,
                       "url": RAW.format(repo=REPO, ref=ref, path=rel),
                       "mirror": MIRROR.format(repo=REPO, ref=ref, path=rel)}
        print(f"{role:13s} {size:>9d} B  via {source:24s} {name}")

    summary = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S %z"),
        "repo": REPO,
        "repo_licence": "MIT (LICENSE on the branches used here: 'MIT License, Copyright (c) 2018 nf-core')",
        "pipeline": {"name": "nf-core/differentialabundance", "version": "2.0.0",
                     "config": "conf/testdata/rnaseq.config", "profile": "test"},
        "primary_data": {
            "accession": "SRP254919",
            "taxon": "Mus musculus",
            "note": "top-1000 coverage genes, 6 samples (3 vs 3); feature lengths in the upstream profile are spoofed",
            "licence": "仓库 MIT；数据本身许可未核实，仅用于演示",
        },
        "gene_sets": {
            "collection": "MSigDB mouse Hallmark (mh.all.v2022.1.Mm.symbols)",
            "licence": "CC BY 4.0 (MSigDB licence terms, versions v2022.1 and above)",
            "licence_url": "https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp",
            "copyright": "Copyright (c) 2004-2025 Broad Institute, Inc., Massachusetts Institute of Technology, "
                         "and Regents of the University of California",
        },
        "commits": {"modules": REF_MODULES, "differentialabundance": REF_DA},
        "files": files,
        "attempts": attempts,
    }
    (out.parent / "demo_registry.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                                                   encoding="utf-8")
    ok = sum(attempt["ok"] for attempt in attempts)
    print(f"\nfiles: {len(files)}  attempts: {len(attempts)}  ok: {ok}  failed: {len(attempts) - ok}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent / "demo")
