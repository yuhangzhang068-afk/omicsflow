#!/usr/bin/env python3
"""Optional pVACtools backend smoke check (never a hard dependency, never blocks the gate).

If pVACtools is not installed in the active environment the check records
status=NOT_EVALUATED with the concrete reason and exits 0, so the module gate keeps
working with MHCflurry only.  When pVACtools *is* installed it verifies the CLI is
callable and reports its version; it does not alter any validated numbers.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "docs" / "PVACTOOLS_SMOKE.md"


def _pvactools_version() -> str | None:
    exe = shutil.which("pvactools")
    if exe:
        try:
            r = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=60)
            line = (r.stdout or r.stderr).strip().splitlines()
            if line:
                return line[0]
        except Exception:  # noqa: BLE001
            pass
    if importlib.util.find_spec("pvactools") is not None:
        import importlib.metadata as md
        try:
            return md.version("pvactools")
        except Exception:  # noqa: BLE001
            return "installed (version unknown)"
    return None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="pVACtools optional backend smoke check")
    ap.add_argument("--out", default=str(DEFAULT_OUT), help="Markdown record path")
    args = ap.parse_args(argv)

    version = _pvactools_version()
    fixture = ROOT / "data" / "public" / "pvactools_test"
    now = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    if version is None:
        result = {
            "status": "NOT_EVALUATED",
            "reason": "pvactools is not installed in this environment (and is intentionally not a "
                      "hard dependency); peptide-generation equivalence is verified against the "
                      "public fixture expected_reference.tsv instead.",
            "fixture": str(fixture.relative_to(ROOT)) if fixture.exists() else None,
            "checked_at_utc": now,
        }
    else:
        result = {
            "status": "AVAILABLE",
            "pvactools_version": version,
            "reason": "pvactools CLI detected; optional backend callable (not used by the default gate).",
            "fixture": str(fixture.relative_to(ROOT)) if fixture.exists() else None,
            "checked_at_utc": now,
        }

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = ["# pVACtools 可选后端 smoke 记录", "",
             f"- 检查时间（UTC）：{now}",
             f"- 状态：**{result['status']}**",
             f"- 原因：{result['reason']}"]
    if "pvactools_version" in result:
        lines.append(f"- 版本：{result['pvactools_version']}")
    lines += ["", "说明：pVACtools 仅作为公开夹具来源与可选外部后端；不作为硬依赖，不参与默认 gate 判定。"]
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
