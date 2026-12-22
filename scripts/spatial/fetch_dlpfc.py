#!/usr/bin/env python3
"""Fetch selected human DLPFC Visium slices from the Zenodo SpatialLIBD mirror.

Source: https://zenodo.org/records/10698880 (DLPFC12.zip, CC-BY-4.0, Maynard et al. 2021).
Only the requested slices' Space Ranger outputs and manual layer annotations are
downloaded with HTTP range requests; the full 2.1 GB archive is never stored.
"""
from __future__ import annotations

import argparse
import io
import sys
import time
from pathlib import Path

import remotezip

URL = "https://zenodo.org/api/records/10698880/files/DLPFC12.zip/content"
# keys we keep, relative to DLPFC12/<slice>/
FILES_TEMPLATE = [
    "{sl}_filtered_feature_bc_matrix.h5",
    "spatial/tissue_positions_list.csv",
    "spatial/scalefactors_json.json",
    "spatial/tissue_hires_image.png",
    "spatial/tissue_lowres_image.png",
]


def fetch(out_root: Path, slices: list[str], timeout: float = 120.0) -> None:
    out_root.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with remotezip.RemoteZip(URL) as z:
        names = z.namelist()
        print(f"archive members: {len(names)} ({time.time() - t0:.1f}s)", flush=True)
        for sl in slices:
            prefix = f"DLPFC12/{sl}/"
            out = out_root / sl
            if (out / "annotations.tsv").is_file() and (out / "filtered_feature_bc_matrix.h5").stat().st_size > 1_000_000:
                print(f"[{sl}] already present, skip", flush=True)
                continue
            wanted = [f"{prefix}{rel.format(sl=sl)}" for rel in FILES_TEMPLATE]
            wanted += [n for n in names if n.startswith(prefix + "gt/layered/") and n.endswith("_barcodes.txt")]
            for member in wanted:
                if member not in names:
                    print(f"[{sl}] missing in archive: {member}", flush=True)
                    continue
                rel = member[len(prefix):]
                if rel.endswith("_filtered_feature_bc_matrix.h5"):
                    rel = "filtered_feature_bc_matrix.h5"
                target = out / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                if target.exists() and target.stat().st_size:
                    continue
                t1 = time.time()
                data = z.read(member)
                target.write_bytes(data)
                print(f"[{sl}] {rel} {len(data)} bytes ({time.time() - t1:.1f}s)", flush=True)
            # build barcode -> layer annotation table
            gt_dir = out / "gt" / "layered"
            rows = []
            if gt_dir.is_dir():
                for f in sorted(gt_dir.glob(f"{sl}_L*_barcodes.txt")):
                    layer = f.name.split("_L")[1].split("_")[0]
                    for line in f.read_text().splitlines():
                        b = line.strip()
                        if b:
                            rows.append((b, layer))
            if rows:
                (out / "annotations.tsv").write_text(
                    "barcode\tlabel\n" + "\n".join(f"{b}\t{lb}" for b, lb in rows) + "\n", encoding="utf-8")
                print(f"[{sl}] annotations.tsv {len(rows)} barcodes", flush=True)
            else:
                print(f"[{sl}] WARNING: no layer barcodes found", flush=True)
    print(f"done in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=".cache/datasets/spatial/dlpfc")
    ap.add_argument("--slices", nargs="+", default=["151673", "151674", "151675"])
    ap.add_argument("--timeout", type=float, default=120.0)
    a = ap.parse_args()
    fetch(Path(a.out), a.slices, a.timeout)
