#!/usr/bin/env python
"""Compare two scrna deliveries run with the same seed/params for byte-identical core outputs.

Excludes timing.json, run_manifest.json, crosscheck verify_report.json (contains elapsed
seconds), MD5.txt / result_tree.html / 00.ReadMe.html (regenerated metadata), engine_reference
and post-hoc evaluation files, and the optional r_reference directory. Core tables (*.tsv),
JSONs and PNG figures must match byte-for-byte (the engine is deterministic; tolerance 1e-8 is
only relevant if a future floating-point difference appears and must be reported explicitly).

Usage:
  python scripts/scrna/check_reproducibility.py --a <dir> --b <dir> [--out <json>]
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

EXCLUDE_NAMES = {
    "timing.json", "run_manifest.json", "verify_report.json", "MD5.txt",
    "result_tree.html", "00.ReadMe.html", "engine_reference.json",
    "singler_annotation_eval.json", "simulated_truth_eval.json",
    "pseudobulk_r_deseq2_check.json", "delivery.json",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True)
    ap.add_argument("--b", required=True)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    A, B = Path(args.a).resolve(), Path(args.b).resolve()
    checked = {"tsv": 0, "json": 0, "png": 0, "md": 0}
    diffs = []
    for p in sorted(A.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(A)
        if p.name in EXCLUDE_NAMES or "r_reference" in rel.parts or "crosscheck_pack" in rel.parts:
            continue
        q = B / rel
        ext = p.suffix.lstrip(".")
        if ext not in checked:
            continue
        checked[ext] += 1
        if not q.is_file():
            diffs.append({"file": str(rel), "reason": "missing_in_b"})
        elif sha256(p) != sha256(q):
            diffs.append({"file": str(rel), "reason": "hash_mismatch",
                          "sha256_a": sha256(p), "sha256_b": sha256(q)})
    payload = {
        "a": str(A), "b": str(B),
        "checked": checked, "total_checked": sum(checked.values()),
        "n_differences": len(diffs), "differences": diffs,
        "excluded": sorted(EXCLUDE_NAMES) + ["98.SupFile/r_reference/", "98.SupFile/crosscheck_pack/"],
        "status": "pass_byte_identical" if not diffs else "deviation",
        "note": "Core tables/JSON/PNG must be byte-identical for a fixed seed; float tolerance 1e-8 is the pre-registered fallback if a difference ever appears.",
    }
    text = json.dumps(payload, ensure_ascii=False, indent=2)
    if args.out:
        Path(args.out).write_text(text, encoding="utf-8")
    print(text)
    return 0 if not diffs else 1


if __name__ == "__main__":
    raise SystemExit(main())
