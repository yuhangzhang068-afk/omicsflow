#!/usr/bin/env python3
"""Run agent-crosscheck verify on the six OmicsFlow modality delivery packs.

Evidence only: reads local `demo_ready/` packages (gitignored) and calls the
sibling `agent-crosscheck` CLI. Writes `docs/crosscheck_six_modalities.json`.
No data leaves the machine.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CROSSCHECK = Path(os.environ.get("CROSSCHECK_ROOT", ROOT.parent / "agent-crosscheck")).resolve()
OUT = ROOT / "docs" / "crosscheck_six_modalities.json"

MODALITIES = [
    ("amplicon_dietswap", "16s_amplicon", "demo_ready/amplicon_dietswap/delivery/0.SupFile/crosscheck_pack"),
    ("metabolomics_nutrimouse", "metabolomics", "demo_ready/metabolomics_nutrimouse/delivery/0.SupFile/crosscheck_pack"),
    ("rnaseq_o19", "bulk_rnaseq", "demo_ready/rnaseq_o19/delivery/0.SupFile/crosscheck_pack"),
    ("scrna_pbmc3k", "scrna", "demo_ready/scrna_pbmc3k/delivery/98.SupFile/crosscheck_pack"),
    ("spatial_dlpfc", "spatial", "demo_ready/spatial_dlpfc/delivery/98.SupFile/crosscheck_pack"),
]


def main() -> int:
    rows = []
    ok = True
    for name, modality, rel in MODALITIES:
        pack = ROOT / rel
        if not pack.is_dir():
            rows.append({"dataset": name, "modality": modality, "status": "missing", "pack": rel})
            ok = False
            continue
        out_json = ROOT / ".cache" / "t8_crosscheck_six" / f"{name}.json"
        out_json.parent.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        proc = subprocess.run(
            [sys.executable, "-m", "crosscheck", "verify", str(pack), "--out", str(out_json)],
            cwd=str(CROSSCHECK),
            env=dict(os.environ, PYTHONPATH=str(CROSSCHECK)),
            capture_output=True, text=True, timeout=300,
        )
        detail = json.loads(out_json.read_text(encoding="utf-8")) if out_json.is_file() else {}
        summary = detail.get("summary") or {}
        refuted = summary.get("refuted", summary.get("REFUTED"))
        status = "pass" if proc.returncode == 0 and int(refuted or 0) == 0 else "fail"
        if status != "pass":
            ok = False
        rows.append({
            "dataset": name, "modality": modality, "pack": rel, "status": status,
            "seconds": round(time.time() - t0, 2), "summary": summary,
            "exit_code": proc.returncode, "stdout_tail": proc.stdout[-300:],
        })
    payload = {
        "schema": "omicsflow.crosscheck_six/1", "date": time.strftime("%Y-%m-%d"),
        "crosscheck_root_commit": subprocess.run(
            ["git", "-C", str(CROSSCHECK), "rev-parse", "--short", "HEAD"],
            capture_output=True, text=True).stdout.strip(),
        "all_pass": ok, "items": rows,
    }
    OUT.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for r in rows:
        print(f"{r['dataset']:24s} {r['status']:6s} {r.get('summary')}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
