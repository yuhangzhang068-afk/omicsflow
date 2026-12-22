#!/usr/bin/env python3
"""Two clean-clone drills: clone tracked HEAD, install, run precommit + tests + demo.

Requires a clean committed tree (only committed files are cloned). Writes
docs/CLEAN_CLONE_DRILL.md and removes the clones afterwards by default.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WS = ROOT / ".cache" / "clean_clone_drill"
OUT = ROOT / "docs" / "CLEAN_CLONE_DRILL.md"


def run(cmd: list[str], cwd: Path, timeout: int = 900) -> tuple[int, float, str]:
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=str(cwd), text=True, capture_output=True, timeout=timeout)
    tail = (proc.stdout + "\n" + proc.stderr).strip().splitlines()[-8:]
    return proc.returncode, round(time.time() - t0, 2), "\n".join(tail)


def one(index: int) -> dict:
    dest = WS / f"clone{index}"
    if dest.exists():
        shutil.rmtree(dest)
    WS.mkdir(parents=True, exist_ok=True)
    steps = []
    rc, sec, tail = run(["git", "clone", "-q", str(ROOT), str(dest)], WS)
    steps.append(("git clone", rc, sec, tail))
    if rc != 0:
        return {"index": index, "ok": False, "steps": steps}
    uv = shutil.which("uv") or str(Path.home() / ".local/bin/uv")
    # Use a fresh venv from the lock (hashes) and editable install
    rc, sec, tail = run([uv, "venv", "--python", "3.13", ".venv"], dest, timeout=300)
    steps.append(("uv venv 3.13", rc, sec, tail))
    if rc == 0:
        rc, sec, tail = run([uv, "pip", "install", "--python", ".venv/bin/python",
                             "--require-hashes", "--no-deps", "-r", "requirements.lock"], dest, timeout=600)
        steps.append(("install requirements.lock", rc, sec, tail))
    if rc == 0:
        rc, sec, tail = run([uv, "pip", "install", "--python", ".venv/bin/python",
                             "--no-deps", "-e", "."], dest, timeout=300)
        steps.append(("editable install", rc, sec, tail))
    if rc == 0:
        rc, sec, tail = run([".venv/bin/python", "scripts/precommit_check.py"], dest)
        steps.append(("precommit_check", rc, sec, tail))
    if rc == 0:
        rc, sec, tail = run([".venv/bin/python", "-m", "unittest", "discover", "-s", "tests"], dest, timeout=2400)
        steps.append(("unittest discover", rc, sec, tail))
    ok = rc == 0
    steps = [s for s in steps if len(s) == 4]
    total = round(sum(s[2] for s in steps), 2)
    return {"index": index, "ok": ok, "total_seconds": total, "steps": steps}


def main() -> int:
    results = [one(1), one(2)]
    lines = [
        "# 干净克隆演练记录（两次，T8）", "",
        f"- 日期：{time.strftime('%Y-%m-%d')}",
        "- 方法：`git clone` 当前已提交 HEAD 到全新目录 → 新建 `.venv`（Python 3.13）→ 按 `requirements.lock --require-hashes` 安装 → editable 安装 → `precommit_check` → 全量 `unittest discover -s tests`。",
        "- 不在克隆内：`.cache/`、`demo_ready/`、未跟踪设计文件（均被 gitignore，因此只验证已提交产物）。", "",
    ]
    for r in results:
        lines += [f"## 第 {r['index']} 次", "",
                  f"- 结果：**{'通过' if r['ok'] else '失败'}**；总耗时 {r.get('total_seconds', '—')} s", "",
                  "| 步骤 | 退出码 | 耗时 (s) | 末尾输出 |", "|---|---:|---:|---|"]
        for name, rc, sec, tail in r["steps"]:
            one_line = tail.replace("|", "\\|").replace("\n", " / ")[-220:]
            lines.append(f"| {name} | {rc} | {sec} | `{one_line}` |")
        lines.append("")
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    for r in results:
        print(f"drill {r['index']}: ok={r['ok']} total={r.get('total_seconds')}s")
        for name, rc, sec, tail in r["steps"]:
            print(f"  {name}: rc={rc} {sec}s :: {tail.splitlines()[-1] if tail else ''}")
    if "--keep" not in sys.argv and WS.exists():
        shutil.rmtree(WS, ignore_errors=True)
    return 0 if all(r["ok"] for r in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
