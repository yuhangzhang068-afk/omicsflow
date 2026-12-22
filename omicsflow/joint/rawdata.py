"""01.RawData for the joint package: provenance, download script, hashes, dataset summary.

Raw data files are public but not redistributed; this module verifies the local raw-data
directory, writes the SHA-256 manifest and a self-contained download script so the package
documents exactly which files were used and how to fetch them again.
"""

from __future__ import annotations

import csv
import shutil
from collections import Counter
from pathlib import Path

from .common import JointError, write_json
from .delivery import write_module_readme
from .fetch_data import SOURCES, fetch_all, write_manifest


def summarize_sdrf(sdrf_path: Path) -> dict:
    """Summarise E-MTAB-5061 SDRF (cell quality, inferred cell type, disease, individual)."""
    col_quality = "Characteristics [single cell quality]"
    col_ct = "Characteristics [inferred cell type]"
    col_disease = "Factor Value [disease]"
    col_ind = "Characteristics [individual]"
    total = 0
    ok = 0
    healthy_ok = 0
    t2d_ok = 0
    ct_all = Counter()
    ct_ok = Counter()
    ct_healthy = Counter()
    individuals_ok = Counter()
    with Path(sdrf_path).open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            total += 1
            quality = (row.get(col_quality) or "").strip()
            ct = (row.get(col_ct) or "").strip()
            disease = (row.get(col_disease) or "").strip()
            ind = (row.get(col_ind) or "").strip()
            ct_all[ct] += 1
            if quality != "OK":
                continue
            ok += 1
            ct_ok[ct] += 1
            individuals_ok[ind] += 1
            if disease == "normal":
                healthy_ok += 1
                ct_healthy[ct] += 1
            elif "diabetes" in disease:
                t2d_ok += 1
    return {
        "cells_total": total,
        "cells_quality_ok": ok,
        "healthy_quality_ok": healthy_ok,
        "t2d_quality_ok": t2d_ok,
        "individuals_quality_ok": dict(sorted(individuals_ok.items(), key=lambda kv: (-kv[1], kv[0]))),
        "cell_types_quality_ok": dict(sorted(ct_ok.items(), key=lambda kv: (-kv[1], kv[0]))),
        "healthy_cell_types_quality_ok": dict(sorted(ct_healthy.items(), key=lambda kv: (-kv[1], kv[0]))),
    }


def prepare_rawdata(raw_dir: Path, out_root: Path) -> dict:
    """Verify raw files, write 01.RawData/{data_sources.json,sha256sums.txt,fetch_data.py,README.md}."""
    raw_dir = Path(raw_dir)
    level_dir = Path(out_root) / "01.RawData"
    level_dir.mkdir(parents=True, exist_ok=True)
    verification = fetch_all(raw_dir, check_only=True)
    if not verification["ok"]:
        bad = [f"{f['file']} ({f['detail']})" for f in verification["files"] if not f["verified"]]
        raise JointError("raw data verification failed: " + "; ".join(bad), code="E_JOINT_RAWDATA")
    write_manifest(raw_dir, verification)
    for name in ("data_sources.json", "sha256sums.txt"):
        shutil.copyfile(raw_dir / name, level_dir / name)
    shutil.copyfile(Path(__file__).with_name("fetch_data.py"), level_dir / "fetch_data.py")
    sdrf = raw_dir / [s["file"] for s in SOURCES if s["id"] == "EMTAB5061_sdrf"][0]
    summary = {
        "schema": "omicsflow.joint.rawdata_summary/1",
        "E-MTAB-5061": summarize_sdrf(sdrf),
    }
    write_json(level_dir / "rawdata_summary.json", summary)
    write_module_readme(
        level_dir, "01.RawData",
        files=[
            ("data_sources.json", "数据来源、URL、字节数、SHA-256 与再分发说明", "Sources, URLs, bytes, SHA-256 and redistribution notes"),
            ("sha256sums.txt", "四个输入文件的 SHA-256 校验和", "SHA-256 checksums of the four input files"),
            ("fetch_data.py", "独立下载与校验脚本（仅标准库）：--out DIR 或 --check", "Standalone download and verification script (stdlib only): --out DIR or --check"),
            ("rawdata_summary.json", "E-MTAB-5061 SDRF 细胞质控/细胞类型/供体汇总", "E-MTAB-5061 SDRF cell quality / cell type / donor summary"),
        ],
        how_zh="公共原始数据不随交付包再分发；包内只保留下载脚本、哈希与出处。复现时运行 `python3 fetch_data.py --out <raw_dir>`，再确认全部 OK。"
               "rawdata_summary.json 给出单细胞参考构建前的细胞计数（3,514 个细胞中质控 OK 2,209 个，其中健康 1,097 个）。",
        how_en="Public raw data are not redistributed in the package; only the download script, hashes and provenance are included. "
               "Run `python3 fetch_data.py --out <raw_dir>` and confirm all files verify OK. rawdata_summary.json records cell counts "
               "before reference construction (2,209 quality-OK of 3,514 cells; 1,097 healthy).",
        methods_zh="E-MTAB-5061：ArrayExpress/BioStudies 公开数据（Segerstolpe 2016，IDF 未声明单独数据许可）；GSE50244：GEO 公开数据（Fadista 2014），"
                   "使用 MuSiC 教程数据页的预处理 ExpressionSet。两者均仅本地使用、不再分发。",
        methods_en="E-MTAB-5061: public ArrayExpress/BioStudies data (Segerstolpe 2016; no separate data licence in the IDF); "
                   "GSE50244: public GEO data (Fadista 2014) using the pre-processed ExpressionSet from the MuSiC tutorial data page. "
                   "Both are used locally only and not redistributed.",
    )
    return {"verification": verification, "summary": summary}
