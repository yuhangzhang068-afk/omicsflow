"""Package-root handover files for the joint analysis (same set as the RNA-seq and 16S packages).

Writes README.md, METHODS.md, QC_SUMMARY.md, SOFTWARE_VERSIONS.tsv and repro/ from the values
of the current run. Module READMEs are written elsewhere and are not touched here.
"""

from __future__ import annotations

import shlex
from pathlib import Path

from .common import fmt
from .contrast import target_of


def _software(ctx: dict) -> str:
    rows = [("software", "version")]
    rows += sorted((str(k), str(v)) for k, v in ctx["versions"].items())
    return "".join(f"{a}\t{b}\n" for a, b in rows)


def _qc_summary(ctx: dict) -> str:
    s = ctx["summaries"]
    deconv, kt, bm, ps = s["deconv"], s["known_truth"], s["bulk_mapping"], s["pseudobulk"]
    music, bisque = kt["methods"]["music"], kt["methods"]["bisque"]
    agree = deconv["method_agreement"]
    n = deconv["group_differences"]
    bulk = bm["bulk_de"]
    n_sig = sum(v["n_significant"] for v in ps["per_cell_type"].values())
    rows = [
        ("样本 / Samples", f"Normal {n['n_normal']}, T2D {n['n_t2d']}, HbA1c 缺失 / missing {n['n_missing_hba1c']}", "—"),
        ("MuSiC known-truth RMSD / Pearson r", f"{fmt(music['rmsd'], 4)} / {fmt(music['pearson_r'], 4)}", music["status"]),
        ("BisqueRNA known-truth RMSD / Pearson r", f"{fmt(bisque['rmsd'], 4)} / {fmt(bisque['pearson_r'], 4)}", bisque["status"]),
        ("方法一致性 / Method agreement (median per type, pooled r)",
         f"{fmt(agree['median_type_pearson_r'], 4)}, {fmt(agree['overall_pearson_r'], 4)}", agree["status"]),
        ("beta marker 方向 / beta marker direction", fmt(bm["decoupler"]["scores"]["beta"], 4), bm["status"]),
        ("Bulk DE (BH<0.05)", f"{bulk['significant_bh_0.05']} (up {bulk['up']}, down {bulk['down']})", "—"),
        ("Pseudobulk DE (p_adj.loc<0.05)", str(n_sig), "—"),
    ]
    lines = ["# 质控摘要 / QC summary", "", "| 项目 / Item | 数值 / Value | 状态 / Status |", "|---|---|---|"]
    lines += [f"| {a} | {b} | {c} |" for a, b, c in rows]
    lines += ["", "`deviation` 表示该项未达运行前固定的阈值，阈值保持原值。",
              "`deviation` means the pre-registered threshold was not met; thresholds are unchanged.", ""]
    lines += [f"- {w['zh']}\n  {w['en']}" for w in ctx["warnings"]]
    return "\n".join(lines) + "\n"


def _readme(ctx: dict) -> str:
    ref = ctx["reference"]
    tgt = target_of(ref)
    return f"""# {ctx['name']} · bulk + 单细胞联合分析 / bulk + single-cell joint analysis

比较方向 / Comparison: **{tgt} − {ref}**

## 从这里开始 / Start here

| 文件 / File | 内容 / Content |
|---|---|
| `99.Report/report.html` | 完整报告，含客户填写区 / Full report with the client interpretation area |
| `QC_SUMMARY.md` | 质控结论与阈值状态 / QC results and threshold status |
| `METHODS.md` | 中英文方法 / Methods in Chinese and English |
| `00.ReadMe.html` | 按目录浏览结果 / Browse results by folder |
| `SOFTWARE_VERSIONS.tsv` | 软件版本 / Software versions |
| `MD5.txt` | 全包文件校验 / Checksums of every file |

## 目录 / Folders

- `01.RawData/` 数据来源、下载脚本与 SHA-256（原始数据不随包分发） / provenance, download script and checksums
- `02.Deconvolution/` 细胞比例 / cell-type proportions
- `03.KnownTruth/` 已知比例检验 / known-truth benchmark
- `04.BulkCellMapping/` bulk 差异与细胞类型映射 / bulk DE and cell-type mapping
- `05.PseudobulkDE/` 单细胞伪 bulk 差异 / pseudobulk DE
- `figures/` 图件 / figures；`98.SupFile/` 参数、许可与数值核对 / parameters, licences, numeric crosscheck

## 复现 / Reproduce

在 OmicsFlow 环境中，先按 `01.RawData/fetch_data.py` 取得原始数据，再运行：
With the OmicsFlow environment active, fetch the raw data with `01.RawData/fetch_data.py`, then run:

```bash
bash repro/run.sh <raw_data_dir>
```

脚本先核对原始数据校验和，再把结果写到本包旁的 `<包名>_rerun/`，本包保持不变。
The script verifies the raw-data checksums and writes to `<package>_rerun/` next to this package.

## 更换比较方向 / Change the comparison direction

运行 `omicsflow joint` 时加 `--reference T2D`，输出到新目录。
Run `omicsflow joint` with `--reference T2D` and a new output directory.
"""


def _write_repro(root: Path, ctx: dict) -> None:
    repro = root / "repro"
    repro.mkdir(parents=True, exist_ok=True)
    files = ctx["raw"]["data_sources"]["files"]
    (repro / "input_checksums.sha256").write_text(
        "".join(f"{f['sha256']}  {f['file']}\n" for f in files), encoding="utf-8")
    seed = int(ctx["runs"]["known_truth"].get("seed", 123))
    script = f"""#!/usr/bin/env bash
# Usage: bash repro/run.sh <raw_data_dir>
set -euo pipefail
pkg="$(cd "$(dirname "${{BASH_SOURCE[0]}}")/.." && pwd)"
raw="$(cd "${{1:-${{OMICSFLOW_JOINT_RAW:?usage: bash repro/run.sh <raw_data_dir>}}}}" && pwd)"
(cd "$raw" && shasum -a 256 -c "$pkg/repro/input_checksums.sha256" >/dev/null)
"${{OMICSFLOW_PYTHON:-python3}}" -m omicsflow joint --raw-dir "$raw" --out "$pkg/../$(basename "$pkg")_rerun" \\
  --name {shlex.quote(ctx['name'])} --seed {seed} --reference {ctx['reference']} --stage all
"""
    (repro / "run.sh").write_text(script, encoding="utf-8")
    (repro / "run.sh").chmod(0o755)
    (repro / "versions.lock").write_text(_software(ctx), encoding="utf-8")


def write_handover(root: Path, ctx: dict) -> None:
    report = root / "99.Report"
    methods = (report / "methods_zh.md").read_text(encoding="utf-8") + "\n---\n\n" + \
        (report / "methods_en.md").read_text(encoding="utf-8")
    (root / "METHODS.md").write_text(methods, encoding="utf-8")
    (root / "QC_SUMMARY.md").write_text(_qc_summary(ctx), encoding="utf-8")
    (root / "README.md").write_text(_readme(ctx), encoding="utf-8")
    (root / "SOFTWARE_VERSIONS.tsv").write_text(_software(ctx), encoding="utf-8")
    _write_repro(root, ctx)
