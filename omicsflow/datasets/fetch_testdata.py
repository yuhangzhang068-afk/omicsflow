#!/usr/bin/env python3
"""Fetch the public nf-core test data used by the official nf-core/rnaseq `test` profile.

Every file is tried from raw.githubusercontent.com first and from the jsDelivr CDN as a fallback.
registry.json records the sha256 and byte count of every file plus every download attempt, so the
`files` section can be regenerated from the pinned commits below and compared against a previous
registry. The `generated` timestamp and the `attempts` list describe the run that produced the
file and will differ between runs. The script only reads its own downloaded files; run it with
`python3 -I`.

Both commits are pinned on purpose: resolving the moving `rnaseq` branch through the GitHub API
would make the registry depend on whatever the branch head happens to be, and the API is rate
limited for unauthenticated callers.

usage: fetch_testdata.py <outdir>
"""
import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO = "nf-core/test-datasets"
RAW = "https://raw.githubusercontent.com/{repo}/{ref}/{path}"
MIRROR = "https://cdn.jsdelivr.net/gh/{repo}@{ref}/{path}"
UA = {"User-Agent": "omicsflow-fetch-testdata"}

# nf-core/rnaseq 3.28.0 conf/test.config: samplesheet and reference files.
REF_REFERENCE = "626c8fab639062eade4b10747e919341cbf9b41a"
# Head of the `rnaseq` branch when the Day 1 registry was written: FASTQs and the salmon index.
REF_FASTQ = "9dd6d014f560e182047992834a8d267214fbccd1"

REFERENCE_FILES = [
    "samplesheet/v3.10/samplesheet_test.csv",
    "reference/genome.fasta",
    "reference/genes_with_empty_tid.gtf.gz",
    "reference/genes.gff.gz",
    "reference/transcriptome.fasta",
    "reference/gfp.fa.gz",
    "reference/bbsplit_fasta_list.txt",
    "reference/hisat2.tar.gz",
]
FASTQ_FILES = ["reference/salmon_2.11.0.tar.gz"]


def http_get(url, timeout=40):
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read(), r.geturl()


def fetch(path, ref, dest, attempts_log):
    """Download `path` at commit `ref` into `dest`; return (sha256, bytes, source_used)."""
    urls = [("raw.githubusercontent.com", RAW)] * 2 + [("cdn.jsdelivr.net", MIRROR)] * 3
    last = None
    for source, template in urls:
        url = template.format(repo=REPO, ref=ref, path=path)
        t0 = time.time()
        try:
            data, _ = http_get(url)
            if not data:
                raise ValueError("empty body")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            attempts_log.append({"path": path, "source": source, "ok": True, "seconds": round(time.time() - t0, 2)})
            return hashlib.sha256(data).hexdigest(), len(data), source
        except Exception as e:  # noqa: BLE001 - any failure means "try the next mirror"
            attempts_log.append({"path": path, "source": source, "ok": False, "seconds": round(time.time() - t0, 2),
                                 "error": f"{type(e).__name__}: {str(e)[:120]}"})
            last = e
            time.sleep(1)
    raise RuntimeError(f"could not download {path}: {last}")


def main(outdir):
    out = Path(outdir)
    registry = {}
    attempts = []

    def get(rel, ref, sub="rnaseq"):
        sha, size, source = fetch(rel, ref, out / sub / rel, attempts)
        registry[f"{sub}/{rel}"] = {"ref": ref, "path": rel, "sha256": sha, "bytes": size, "source_used": source,
                                    "url": RAW.format(repo=REPO, ref=ref, path=rel),
                                    "mirror": MIRROR.format(repo=REPO, ref=ref, path=rel)}
        print(f"{sub:9s} {size:>9d} B  via {source:24s} {rel}")
        return sha

    for rel in REFERENCE_FILES:
        get(rel, REF_REFERENCE)
    for rel in FASTQ_FILES:
        get(rel, REF_FASTQ)

    # FASTQs referenced by the samplesheet.
    sheet = (out / "rnaseq/samplesheet/v3.10/samplesheet_test.csv").read_text().splitlines()
    fastqs = sorted({m for line in sheet for m in re.findall(r"https://raw\.githubusercontent\.com/nf-core/test-datasets/rnaseq/([^,\s]+)", line)})
    for rel in fastqs:
        get(rel, REF_FASTQ)

    # Reference sequences referenced by the BBSplit contamination list (the pipeline needs the
    # sequences themselves, not just the list).
    bbsplit = (out / "rnaseq/reference/bbsplit_fasta_list.txt").read_text().splitlines()
    bbsplit_refs = sorted({m for line in bbsplit for m in re.findall(r"https://raw\.githubusercontent\.com/nf-core/test-datasets/rnaseq/([^,\s]+)", line)})
    for rel in bbsplit_refs:
        get(rel, REF_REFERENCE)

    summary = {"generated": time.strftime("%Y-%m-%d %H:%M:%S %z"), "repo": REPO,
               "repo_licence": "MIT (LICENSE on the rnaseq branch: 'MIT License, Copyright (c) 2018 nf-core')",
               "primary_data": {"accession": "GSE110004",
                                "title": "Repression of Divergent Noncoding Transcription by a Sequence-Specific Transcription Factor",
                                "taxon": "Saccharomyces cerevisiae",
                                "source": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE110004"},
               "commits": {"reference_ref": REF_REFERENCE, "fastq_ref": REF_FASTQ},
               "files": registry, "attempts": attempts}
    (out / "registry.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    ok = sum(a["ok"] for a in attempts)
    print(f"\nfiles: {len(registry)}  attempts: {len(attempts)}  ok: {ok}  failed: {len(attempts) - ok}")
    raw_ok = sum(a["ok"] and a["source"] == "raw.githubusercontent.com" for a in attempts)
    mirror_ok = sum(a["ok"] and a["source"] == "cdn.jsdelivr.net" for a in attempts)
    print(f"served by raw.githubusercontent.com: {raw_ok}   served by jsDelivr fallback: {mirror_ok}")


if __name__ == "__main__":
    main(sys.argv[1])
