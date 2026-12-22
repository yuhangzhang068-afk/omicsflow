#!/usr/bin/env python3
"""借用优先硬指标检查器（通用，零依赖）。

用法（在各仓库根目录）：
    python3 scripts/borrow_check.py --ledger docs/BORROW_LEDGER.csv --profile full
退出码：0 全部达标；1 有未达标项（make check 必须调用）；2 台账格式错误。

只统计**有证据**的行：
  seen        台账总行数（去重 name）
  deep        license 与 last_commit 均已填写
  smoke       smoke_log 指向的文件真实存在且非空
  adopted     decision=adopt 且 integration_path 存在，且名称出现在依赖清单或集成文件中
  load_bearing  adopted 中 role ∈ {base, load_bearing}
  base        adopted 中 role = base（架构底座：整个产品建在它之上或以它为骨架）
  skill_mcp   adopted 中 role = skill_mcp（社区 Skill / MCP / 插件 / CLI 智能体工具）
许可证闸：GPL/AGPL/LGPL/未知 许可证，且 usage_mode=embed 的采用项判不通过（只允许 call / reference）。
"""
import argparse
import csv
import re
import sys
from datetime import date, datetime
from pathlib import Path

COLUMNS = [
    "id", "name", "url", "license", "version", "last_commit", "category", "layer", "role",
    "usage_mode", "decision", "smoke_log", "integration_path", "removal_effect",
    "replaces_own_module", "notes",
]
PROFILES = {
    # 产品级（OmicsFlow / Provenio / ET Lab）
    "full": dict(seen=60, deep=20, smoke=15, load_bearing=10, base=3, skill_mcp=2),
    # 工具级（crosscheck / Otherline / 作品集站点）
    "compact": dict(seen=40, deep=14, smoke=10, load_bearing=7, base=2, skill_mcp=2),
}
PERMISSIVE = re.compile(
    r"^(mit|bsd|bsd-2-clause|bsd-3-clause|apache-2\.0|apache 2\.0|isc|mpl-2\.0|ofl|sil ofl|cc0|cc-by|cc-by-4\.0|"
    r"unlicense|zlib|python-2\.0|psf|0bsd|public domain)", re.I)
COPYLEFT = re.compile(r"(gpl|agpl|lgpl|eupl|cecill|sspl|bsl|business source|commons clause)", re.I)
MANIFESTS = [
    "package.json", "pnpm-lock.yaml", "package-lock.json", "yarn.lock", "pyproject.toml", "requirements.txt",
    "requirements-sc.lock", "uv.lock", "poetry.lock", "environment.yml", "DESCRIPTION", "renv.lock",
    "Cargo.toml", "go.mod", "Pipfile", "apps/web/package.json", "web/package.json", "apps/mobile/package.json",
    "mcp.json", ".mcp.json", "skills.lock",
]


def load(path):
    p = Path(path)
    if not p.exists():
        print(f"[格式错误] 台账不存在：{path}")
        sys.exit(2)
    with p.open(encoding="utf-8", newline="") as f:
        r = csv.DictReader(f)
        missing = [c for c in COLUMNS if c not in (r.fieldnames or [])]
        if missing:
            print(f"[格式错误] 台账缺少列：{missing}\n应有列：{COLUMNS}")
            sys.exit(2)
        return [row for row in r if (row.get("name") or "").strip()]


def manifest_text(root):
    chunks = []
    for m in MANIFESTS:
        f = root / m
        if f.exists():
            chunks.append(f.read_text(encoding="utf-8", errors="ignore").lower())
    return "\n".join(chunks)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ledger", default="docs/BORROW_LEDGER.csv")
    ap.add_argument("--profile", choices=PROFILES, default="full")
    ap.add_argument("--root", default=".")
    a = ap.parse_args()
    root = Path(a.root).resolve()
    rows = load(root / a.ledger)
    fl = PROFILES[a.profile]
    mtext = manifest_text(root)
    problems, warns = [], []

    seen_names, deep, smoke, adopted = set(), 0, 0, []
    for r in rows:
        name = r["name"].strip()
        key = name.lower()
        if key in seen_names:
            warns.append(f"重复条目：{name}")
            continue
        seen_names.add(key)
        if r["license"].strip() and r["last_commit"].strip():
            deep += 1
            try:
                d = datetime.strptime(r["last_commit"].strip()[:10], "%Y-%m-%d").date()
                if (date.today() - d).days > 730 and r["decision"].strip() == "adopt":
                    warns.append(f"{name}：最后提交超过 24 个月，采用需写明理由")
            except ValueError:
                warns.append(f"{name}：last_commit 日期格式应为 YYYY-MM-DD")
        sl = r["smoke_log"].strip()
        if sl and (root / sl).exists() and (root / sl).stat().st_size > 0:
            smoke += 1
        if r["decision"].strip() == "adopt":
            ip = r["integration_path"].strip()
            ok_path = bool(ip) and any((root / p.strip()).exists() for p in ip.split(";"))
            ok_dep = key in mtext or any(
                key in (root / p.strip()).read_text(encoding="utf-8", errors="ignore").lower()
                for p in ip.split(";") if p.strip() and (root / p.strip()).is_file()
            ) if ok_path else False
            if not (ok_path and ok_dep):
                problems.append(f"{name}：标为采用，但集成路径不存在或在依赖清单/集成文件里找不到名称（不计入采用数）")
                continue
            lic = r["license"].strip()
            mode = r["usage_mode"].strip().lower()
            if (COPYLEFT.search(lic) or not lic) and mode == "embed":
                problems.append(f"{name}：许可证 {lic or '未知'} 不允许 embed（只能 call/reference）")
                continue
            if not PERMISSIVE.match(lic) and not COPYLEFT.search(lic):
                warns.append(f"{name}：许可证 {lic or '未知'} 不在白名单，需人工确认")
            if not r["removal_effect"].strip():
                warns.append(f"{name}：缺 removal_effect（移除它会坏掉什么），不能证明承重")
            adopted.append(r)

    lb = [r for r in adopted if r["role"].strip() in ("base", "load_bearing") and r["removal_effect"].strip()]
    base = [r for r in adopted if r["role"].strip() == "base" and r["removal_effect"].strip()]
    sk = [r for r in adopted if r["role"].strip() == "skill_mcp"]
    stats = dict(seen=len(seen_names), deep=deep, smoke=smoke, load_bearing=len(lb), base=len(base), skill_mcp=len(sk))
    print(f"画像 {a.profile}；达标线 {fl}")
    print(f"实测 {stats}")
    for k, need in fl.items():
        if stats[k] < need:
            problems.append(f"未达标：{k} = {stats[k]} < {need}")
    own = root / "docs/OWN_CODE_JUSTIFICATION.md"
    if not own.exists():
        problems.append("缺 docs/OWN_CODE_JUSTIFICATION.md（每个 L0–L2 自写模块的替代方案核对与理由）")
    audit = root / "docs/ARCHITECTURE_BORROW_AUDIT.md"
    if not audit.exists():
        problems.append("缺 docs/ARCHITECTURE_BORROW_AUDIT.md（按层统计自写/借用，含替换计划）")
    for w in warns:
        print("  警告：", w)
    if problems:
        print("\n未通过：")
        for p in problems:
            print("  ✗", p)
        sys.exit(1)
    print("\n通过：借用优先硬指标全部达标。")


if __name__ == "__main__":
    main()
