#!/usr/bin/env python3
"""Download and verify the two public datasets for the bulk + single-cell joint analysis.

Datasets (public, not redistributed; only this script and SHA-256 hashes ship in the
delivery package):
  * E-MTAB-5061 (Segerstolpe et al. 2016, human pancreas Smart-seq2 single cells):
      - pancreas_refseq_rpkms_counts_3514sc.txt (RPKM + raw counts for 3514 cells)
      - E-MTAB-5061.sdrf.txt (sample/cell annotations)
      - E-MTAB-5061.idf.txt (study metadata)
  * GSE50244 (Fadista et al. 2014, human pancreatic islets bulk RNA-seq; the
    pre-processed ExpressionSet distributed on the MuSiC tutorial data page):
      - GSE50244bulkeset.rds

Usage:
    python3 fetch_data.py --out <dir>            # download missing files, verify all
    python3 fetch_data.py --out <dir> --check    # verify existing files only
    python3 fetch_data.py --list                 # print manifest JSON
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

SCHEMA = "omicsflow.joint.data_sources/1"
RETRIEVED = "2026-12-21"

# Public URLs; fallbacks are tried in order when the primary host fails.
SOURCES = [
    {
        "id": "EMTAB5061_counts",
        "dataset": "E-MTAB-5061",
        "file": "pancreas_refseq_rpkms_counts_3514sc.txt",
        "url": "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/061/E-MTAB-5061/Files/pancreas_refseq_rpkms_counts_3514sc.txt",
        "fallbacks": [
            "https://www.ebi.ac.uk/biostudies/files/E-MTAB-5061/pancreas_refseq_rpkms_counts_3514sc.txt",
        ],
        "bytes": 722957491,
        "sha256": "e51b72df9bbb4a5a6aed46ffb3345783dbce5b03d4718ca35b3ac45ce54e38c3",
        "description": "E-MTAB-5061 processed data: 26,179 RefSeq genes (+92 ERCC spike-ins +eGFP) x 3,514 cells; columns 1:3514 RPKM, columns 3515:7028 raw read counts",
        "license": "Public ArrayExpress/BioStudies release (2016-09-22); study IDF declares no explicit data licence; not redistributed here",
        "redistributable": False,
    },
    {
        "id": "EMTAB5061_sdrf",
        "dataset": "E-MTAB-5061",
        "file": "E-MTAB-5061.sdrf.txt",
        "url": "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/061/E-MTAB-5061/Files/E-MTAB-5061.sdrf.txt",
        "fallbacks": [
            "https://www.ebi.ac.uk/biostudies/files/E-MTAB-5061/E-MTAB-5061.sdrf.txt",
        ],
        "bytes": 2665069,
        "sha256": "65161475631723b384fcacdb2bbcdfbcfcb93fcdfe25c58fa23f474e95e5572b",
        "description": "E-MTAB-5061 sample and data relationship file (3,514 cells; quality, inferred cell type, individual, disease)",
        "license": "Public ArrayExpress/BioStudies release (2016-09-22); no explicit licence declared; not redistributed here",
        "redistributable": False,
    },
    {
        "id": "EMTAB5061_idf",
        "dataset": "E-MTAB-5061",
        "file": "E-MTAB-5061.idf.txt",
        "url": "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/061/E-MTAB-5061/Files/E-MTAB-5061.idf.txt",
        "fallbacks": [
            "https://www.ebi.ac.uk/biostudies/files/E-MTAB-5061/E-MTAB-5061.idf.txt",
        ],
        "bytes": 5899,
        "sha256": "8a2569933ddcd91399c53923c71fdbe22c0940205c401f032cb72a05c13d0201",
        "description": "E-MTAB-5061 investigation description file (study metadata, protocol, publication)",
        "license": "Public ArrayExpress/BioStudies release (2016-09-22); no explicit licence declared; not redistributed here",
        "redistributable": False,
    },
    {
        "id": "GSE50244_bulkeset",
        "dataset": "GSE50244",
        "file": "GSE50244bulkeset.rds",
        "url": "https://xuranw.github.io/MuSiC/data/GSE50244bulkeset.rds",
        "fallbacks": [
            "https://raw.githubusercontent.com/xuranw/MuSiC/master/data/GSE50244bulkeset.rds",
        ],
        "bytes": 4720607,
        "sha256": "f69d2da109da630e0654b736bbe5ddaa1bb834288901d087ffedf9b3165c2db3",
        "description": "GSE50244 human pancreatic islets bulk RNA-seq pre-processed ExpressionSet (32,581 features x 89 samples; sampleID, SubjectName, age, bmi, hba1c, gender, tissue); hosted on the MuSiC tutorial data page",
        "license": "Original GEO series GSE50244 public data (no explicit licence declared); pre-processed ExpressionSet redistributed by the MuSiC authors at xuranw.github.io/MuSiC/data; not redistributed here",
        "redistributable": False,
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_file(path: Path, spec: dict) -> tuple[bool, str]:
    if not path.is_file():
        return False, "missing"
    size = path.stat().st_size
    if spec.get("bytes") and size != spec["bytes"]:
        return False, f"size {size} != {spec['bytes']}"
    digest = sha256_file(path)
    if digest != spec["sha256"]:
        return False, f"sha256 {digest} != {spec['sha256']}"
    return True, "ok"


def _download(url: str, dest: Path, timeout: int = 60, retries: int = 3) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "omicsflow-joint-fetch/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp, part.open("wb") as out:
                shutil.copyfileobj(resp, out, length=1 << 20)
            part.replace(dest)
            return
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(2 * (attempt + 1))
    if part.exists():
        part.unlink()
    raise RuntimeError(f"download failed for {url}: {last_err}")


def fetch_all(out_dir: Path, *, check_only: bool = False, timeout: int = 60) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    results = []
    ok = True
    for spec in SOURCES:
        target = out_dir / spec["file"]
        status, detail = verify_file(target, spec)
        if not status and not check_only:
            errors = []
            for url in [spec["url"], *spec.get("fallbacks", [])]:
                try:
                    _download(url, target, timeout=timeout)
                    break
                except Exception as exc:  # noqa: BLE001
                    errors.append(f"{url}: {exc}")
            status, detail = verify_file(target, spec)
            if not status:
                detail = detail + " | " + "; ".join(errors)
        ok = ok and status
        results.append({
            "id": spec["id"], "dataset": spec["dataset"], "file": spec["file"],
            "verified": status, "detail": detail,
            "sha256": spec["sha256"] if status else None,
        })
    return {"schema": SCHEMA, "ok": ok, "files": results}


def write_manifest(out_dir: Path, verification: dict) -> None:
    """Write sha256sums.txt and data_sources.json into the raw-data directory."""
    out_dir = Path(out_dir)
    lines = []
    for spec in SOURCES:
        target = out_dir / spec["file"]
        if target.is_file():
            lines.append(f"{sha256_file(target)}  {spec['file']}")
    (out_dir / "sha256sums.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    manifest = {
        "schema": SCHEMA,
        "retrieved": RETRIEVED,
        "redistribution": ("Raw data files are NOT redistributed in this delivery package; "
                           "only the download script, SHA-256 hashes and provenance metadata are included."),
        "files": [
            {k: spec[k] for k in ("id", "dataset", "file", "url", "fallbacks", "bytes",
                                  "sha256", "description", "license", "redistributable")}
            for spec in SOURCES
        ],
        "verification": verification,
    }
    (out_dir / "data_sources.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", help="directory holding the raw data files")
    ap.add_argument("--check", action="store_true", help="verify existing files without downloading")
    ap.add_argument("--list", action="store_true", help="print the source manifest and exit")
    ap.add_argument("--timeout", type=int, default=60)
    args = ap.parse_args(argv)
    if args.list:
        print(json.dumps({"schema": SCHEMA, "files": SOURCES}, ensure_ascii=False, indent=2))
        return 0
    if not args.out:
        ap.error("--out is required unless --list is used")
    out_dir = Path(args.out)
    result = fetch_all(out_dir, check_only=args.check, timeout=args.timeout)
    if result["ok"]:
        write_manifest(out_dir, result)
    for item in result["files"]:
        print(f"{'OK' if item['verified'] else 'FAIL'} {item['file']} {item['detail']}")
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
