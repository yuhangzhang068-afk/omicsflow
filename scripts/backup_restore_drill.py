#!/usr/bin/env python3
"""Backup/restore drill on a real numbered delivery package (local only).

Creates a tar.gz, extracts it to a fresh directory, verifies every file's sha256,
checks MD5.txt (if present), and re-runs agent-crosscheck verify on the restored
crosscheck pack. Writes docs/BACKUP_RESTORE_DRILL.md.

Usage: python3 scripts/backup_restore_drill.py [package_dir]
"""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else ROOT / "demo_ready/scrna_pbmc3k/delivery"
WS = ROOT / ".cache/backup_restore"
CROSSCHECK = (ROOT.parent / "agent-crosscheck").resolve()
OUT = ROOT / "docs/BACKUP_RESTORE_DRILL.md"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def tree(root: Path) -> dict[str, str]:
    return {p.relative_to(root).as_posix(): sha(p)
            for p in sorted(root.rglob("*")) if p.is_file() and not p.is_symlink()}


def main() -> int:
    if not SRC.is_dir():
        print(f"missing package: {SRC}")
        return 2
    if WS.exists():
        shutil.rmtree(WS)
    WS.mkdir(parents=True)
    tar_path = WS / "backup.tgz"
    t0 = time.time()
    with tarfile.open(tar_path, "w:gz") as tf:
        tf.add(SRC, arcname="delivery")
    backup_seconds = round(time.time() - t0, 3)
    tar_sha = sha(tar_path)

    restored_root = WS / "restored"
    restored_root.mkdir()
    t0 = time.time()
    with tarfile.open(tar_path, "r:gz") as tf:
        tf.extractall(restored_root)
    restore_seconds = round(time.time() - t0, 3)
    restored = restored_root / "delivery"

    original_files = tree(SRC)
    restored_files = tree(restored)
    same_names = set(original_files) == set(restored_files)
    mismatches = [k for k in sorted(original_files)
                  if original_files.get(k) != restored_files.get(k)]

    md5_line = "not present"
    md5_bad = None
    md5_file = restored / "MD5.txt"
    if md5_file.is_file():
        bad = 0
        count = 0
        for line in md5_file.read_text(encoding="utf-8").splitlines():
            parts = line.strip().split(None, 1)
            if len(parts) != 2:
                continue
            expect, rel = parts[0].lower(), parts[1].lstrip("*")
            target = restored / rel
            if not target.is_file():
                bad += 1
                continue
            count += 1
            if sha(target) != expect:
                bad += 1
        md5_bad = bad
        md5_line = f"{count} 个文件校验，{bad} 个不一致"

    # crosscheck verify on restored pack
    pack = restored / "98.SupFile" / "crosscheck_pack"
    if not pack.is_dir():
        pack = restored / "0.SupFile" / "crosscheck_pack"
    cc_summary = None
    if pack.is_dir() and CROSSCHECK.is_dir():
        out_json = WS / "restored_verify.json"
        proc = subprocess.run(
            [sys.executable, "-m", "crosscheck", "verify", str(pack), "--out", str(out_json)],
            cwd=str(CROSSCHECK), env={"PYTHONPATH": str(CROSSCHECK), "PATH": "/usr/bin:/bin:/usr/local/bin"},
            capture_output=True, text=True, timeout=300)
        if out_json.is_file():
            cc_summary = json.loads(out_json.read_text(encoding="utf-8")).get("summary")

    ok = (same_names and not mismatches and (md5_bad in (None, 0))
          and (cc_summary is not None and int(cc_summary.get("refuted", 0)) == 0))
    lines = [
        "# 备份与恢复演练记录（BACKUP / RESTORE DRILL）", "",
        f"- 日期：{time.strftime('%Y-%m-%d')}",
        f"- 样本包（公开数据演练）：`{SRC.relative_to(ROOT).as_posix()}`",
        f"- 备份：tar.gz {tar_path.stat().st_size:,} 字节（{backup_seconds} s），sha256 `{tar_sha}`",
        f"- 恢复：解包 {len(restored_files)} 个文件（{restore_seconds} s）到全新目录",
        f"- 一致性：文件名集合一致={'是' if same_names else '否'}；内容不一致={len(mismatches)}；MD5.txt：{md5_line}",
        f"- 恢复后 crosscheck verify：{json.dumps(cc_summary, ensure_ascii=False) if cc_summary else '未运行（包内无 crosscheck_pack 或无 agent-crosscheck）'}",
        "",
        "## 验收标准", "",
        "- 恢复后文件数一致、逐文件 sha256 一致、MD5.txt 通过、crosscheck `refuted=0`。",
        f"- 本次结论：**{'通过' if ok else '未通过'}**。", "",
        "重跑：`python3 scripts/backup_restore_drill.py [package_dir]`（工作目录 `.cache/backup_restore/`）。",
    ]
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"ok={ok} files={len(restored_files)} mismatches={len(mismatches)} md5={md5_line} cc={cc_summary}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
