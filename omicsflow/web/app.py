"""Local-only Web workbench backend for OmicsFlow (T7).

FastAPI thin wrapper around the existing ``omicsflow`` CLI. Analysis logic is never
re-implemented here: every run is a subprocess (``python -m omicsflow ...``) whose
stdout/stderr is streamed to ``run.log`` and whose delivery package is browsed read-only
through ``/api/runs/{id}/...``.  All data stays on 127.0.0.1 under ``workspace``.
"""

from __future__ import annotations

import asyncio
import csv
import hashlib
import html
import io
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import threading
import time
import uuid
import zipfile
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from fastapi import FastAPI, File, HTTPException, Query, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, PlainTextResponse, StreamingResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel

from .. import __version__
from ..package_contract import md5_file

REPO_ROOT = Path(__file__).resolve().parents[2]
MODALITIES = [
    {"id": "scrna", "label_zh": "单细胞转录组", "label_en": "Single-cell RNA-seq",
     "input": "10x mtx 目录 / 10x .h5 / .h5ad", "demo": False,
     "budget_zh": "PBMC3k ≤120 秒 / ≤4 GiB；3 万细胞 ≤10 分钟 / ≤12 GiB"},
    {"id": "spatial", "label_zh": "空间转录组", "label_en": "Spatial transcriptomics",
     "input": "Visium outs 目录 / 带 obsm['spatial'] 的 .h5ad", "demo": True,
     "budget_zh": "单张 Visium ≤120 秒 / ≤4 GiB"},
    {"id": "rnaseq", "label_zh": "转录组差异（RNA-seq）", "label_en": "Bulk RNA-seq",
     "input": "counts TSV + 样本表 TSV（或内置公开示例）", "demo": True,
     "budget_zh": "demo 约 20–60 秒；上传数据取决于基因数"},
    {"id": "amplicon", "label_zh": "16S 扩增子", "label_en": "16S amplicon",
     "input": "物种计数表 TSV + 样本表 TSV", "demo": True,
     "budget_zh": "小型表约 10–60 秒（R 差异丰度另计）"},
    {"id": "metabolomics", "label_zh": "代谢组", "label_en": "Metabolomics",
     "input": "代谢物矩阵 + 样本表（见 CLI 帮助）", "demo": False,
     "budget_zh": "视特征数而定"},
]

STAGES = {
    "scrna": ["[1/7] 导入与格式检查", "[2/7] 质控与双细胞", "[3/7] 标准化与 HVG",
              "[4/7] 降维、聚类与整合", "[5/7] 标志基因与细胞注释",
              "[6/7] 伪批量差异 / 比例 / 富集", "[7/7] 数值核对、报告与交付包"],
    "spatial": ["[1/6] 导入与格式检查", "[2/6] spot 质控与标准化", "[3/6] 降维与空间域聚类",
                "[4/6] 空间可变基因与邻域分析", "[5/6] marker / 叠加图 / 探索性配体受体",
                "[6/6] 数值核对、报告与交付包"],
    "rnaseq": ["[1/5] 导入与格式检查", "[2/5] 样本 QC", "[3/5] 差异表达",
               "[4/5] 富集与报告", "[5/5] 数值核对与交付包"],
    "amplicon": ["[1/5] 导入与格式检查", "[2/5] 多样性分析", "[3/5] 统计检验与差异丰度",
                 "[4/5] 图表与报告", "[5/5] 数值核对与交付包"],
    "metabolomics": ["[1/4] 导入与格式检查", "[2/4] 质控与多变量", "[3/4] 差异与通路",
                     "[4/4] 报告与交付包"],
}

# stage-completion probe files relative to delivery directory (any match advances stage)
STAGE_PROBES = {
    "scrna": ["01.RawData", "02.QC", "03.Normalization_HVG", "05.DimReduction_Clustering",
              "07.CellAnnotation", "10.Enrichment", "99.Report/report.html"],
    "spatial": ["01.RawData", "02.QC", "04.Clustering_SpatialDomains",
                "05.SpatiallyVariableGenes", "07.Markers_Overlay", "99.Report/report.html"],
    "rnaseq": ["inputs", "1.QC", "4.Differential", "5.Enrichment", "6.Report"],
    "amplicon": ["inputs", "1.QC", "4.Differential", "5.Enrichment", "6.Report"],
    "metabolomics": ["inputs", "1.QC", "4.Differential", "6.Report"],
}


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _valid_upload_id(text: str | None) -> bool:
    """Upload ids are generated as 10 lowercase hex chars; reject path traversal."""
    return bool(text) and re.fullmatch(r"[0-9a-f]{10}", str(text)) is not None


def _safe_name(text: str, fallback: str = "run") -> str:
    s = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(text or "")).strip("._")
    return s[:60] or fallback


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_json(path: Path, default: Any = None) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return default


def _find_files(root: Path, pattern: str) -> list[Path]:
    try:
        return sorted(p for p in root.rglob(pattern) if p.is_file() and not p.is_symlink())
    except Exception:
        return []


def _detect_modality(upload_dir: Path, files: list[str]) -> dict:
    names = [f.lower() for f in files]
    has_mtx = any(n.endswith(("matrix.mtx", "matrix.mtx.gz")) for n in names)
    has_feat = any(("features.tsv" in n or "genes.tsv" in n) for n in names)
    has_bc = any(n.startswith("barcodes.tsv") or n.endswith("barcodes.tsv") or "barcodes.tsv.gz" in n for n in names)
    h5ad = [f for f in files if f.lower().endswith(".h5ad")]
    tsvs = [f for f in files if f.lower().endswith((".tsv", ".csv", ".txt"))]
    h5s = [f for f in files if f.lower().endswith((".h5", ".hdf5"))]
    candidates: list[str] = []
    details: dict[str, Any] = {"files": files}
    if has_mtx and has_feat and has_bc:
        candidates.insert(0, "scrna")
        details["scrna_format"] = "10x mtx 目录（matrix.mtx + features/genes + barcodes）"
        details["ok"] = True
        return {"modality": "scrna", "candidates": candidates, "ok": True, "reason": "检测到 10x mtx 三件套（单细胞）", "details": details}
    if h5ad:
        candidates.append("scrna")
        if any("spatial" in n or "visium" in n for n in names) or len(files) == 0:
            candidates.insert(0, "spatial")
        details["h5ad"] = h5ad
        return {"modality": candidates[0], "candidates": candidates, "ok": True,
                "reason": "检测到 .h5ad；如果内含 obsm['spatial'] 可作空间转录组，否则为单细胞",
                "details": details}
    if h5s:
        candidates.append("scrna")
        if any("spatial" in n for n in names):
            candidates.insert(0, "spatial")
        details["h5"] = h5s
        return {"modality": candidates[0], "candidates": candidates, "ok": True,
                "reason": "检测到 10x .h5（单细胞）；Visium 需同时提供 spatial/ 目录", "details": details}
    # inspect tables
    header_map: dict[str, list[str]] = {}
    for f in tsvs:
        p = upload_dir / f
        try:
            with open(p, "r", encoding="utf-8", errors="replace") as fh:
                first = fh.readline().strip()
            sep = "\t" if "\t" in first else ","
            cols = [c.strip().strip('"') for c in first.split(sep)]
            header_map[f] = cols
        except Exception:
            header_map[f] = []
    details["headers"] = {k: v[:20] for k, v in header_map.items()}
    # amplicon table
    amp_table = [f for f, cols in header_map.items() if cols and cols[0] in ("feature_id", "taxa", "taxon", "otu") and len(cols) > 3]
    obs_tables = [f for f, cols in header_map.items() if any(c.lower() in ("sample", "sampleid", "sample_id") for c in cols)]
    if amp_table:
        candidates.insert(0, "amplicon")
        details["amplicon_table"] = amp_table[0]
        details["observations"] = obs_tables[0] if obs_tables else None
        details["columns"] = {c: True for c in header_map.get(obs_tables[0], []) if c.lower() not in ("sample", "sampleid", "sample_id")} if obs_tables else {}
        return {"modality": "amplicon", "candidates": candidates, "ok": bool(obs_tables),
                "reason": "检测到 16S 物种计数表（首列 feature_id）" + ("与样本表" if obs_tables else "，缺样本表"),
                "details": details}
    # rnaseq: one sample table + one matrix table
    if obs_tables:
        matrix_candidates = [f for f in tsvs if f not in obs_tables]
        if matrix_candidates:
            candidates.insert(0, "rnaseq")
            details["counts"] = matrix_candidates[0]
            details["samplesheet"] = obs_tables[0]
            cols = header_map.get(obs_tables[0], [])
            details["columns"] = {c: c.lower() not in ("sample", "sampleid", "sample_id") for c in cols}
            return {"modality": "rnaseq", "candidates": candidates, "ok": True,
                    "reason": "检测到计数矩阵与样本表（bulk RNA-seq）", "details": details}
    return {"modality": None, "candidates": candidates, "ok": False,
            "reason": "未能自动识别模态或缺少关键文件；请手动选择模态或检查文件（需要完整 10x 三件套 / h5ad / 计数表+样本表）",
            "details": details}


class UploadResponse(BaseModel):
    upload_id: str
    files: list[str]
    bytes: int


class DetectRequest(BaseModel):
    upload_id: str | None = None
    modality: str | None = None


class RunRequest(BaseModel):
    name: str | None = None
    modality: str
    source: str = "upload"          # upload | builtin
    upload_id: str | None = None
    builtin: str | None = None
    options: dict[str, Any] = {}


class WebState:
    def __init__(self, workspace: Path, repo_root: Path, python_exe: str):
        self.workspace = workspace
        self.repo_root = repo_root
        self.python_exe = python_exe
        self.runs_file = workspace / "runs.json"
        self.lock = threading.RLock()
        self.runs: dict[str, dict] = {}
        self.procs: dict[str, subprocess.Popen] = {}
        self.executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="omicsflow-web")
        workspace.mkdir(parents=True, exist_ok=True)
        (workspace / "uploads").mkdir(exist_ok=True)
        (workspace / "runs").mkdir(exist_ok=True)
        self._load()

    def _load(self) -> None:
        data = _read_json(self.runs_file, [])
        if isinstance(data, list):
            for item in data:
                if isinstance(item, dict) and item.get("id"):
                    if item.get("status") in ("queued", "running"):
                        item["status"] = "failed"
                        item["error"] = "服务重启，运行被中断"
                    self.runs[item["id"]] = item

    def save(self) -> None:
        with self.lock:
            ordered = sorted(self.runs.values(), key=lambda r: r.get("created_at", ""), reverse=True)
            tmp = self.runs_file.with_suffix(".tmp")
            tmp.write_text(json.dumps(ordered, ensure_ascii=False, indent=2), encoding="utf-8")
            tmp.replace(self.runs_file)


def _resolve_builtin(state: WebState, modality: str, builtin: str | None) -> dict:
    """Return {'input': ..., ...} for curated local/public demo datasets if available."""
    cache = state.repo_root / ".cache"
    if modality == "rnaseq":
        demo_dir = state.repo_root / "omicsflow" / "datasets" / "demo"
        if demo_dir.is_dir():
            return {"kind": "rnaseq_demo"}
    if modality == "spatial":
        if builtin == "sp_mouse_brain":
            h5 = cache / "datasets" / "spatial" / "squidpy" / "anndata" / "visium_hne_adata.h5ad"
            if h5.is_file():
                return {"kind": "spatial_h5ad", "input": str(h5), "name": "mouse_brain",
                        "n_clusters": 15, "cluster_key": "cluster"}
        if builtin == "sp_simulated":
            h5 = cache / "datasets" / "spatial" / "simulated" / "sp_simulated.h5ad"
            if h5.is_file():
                return {"kind": "spatial_h5ad", "input": str(h5), "name": "simulated", "n_clusters": 5}
    if modality == "amplicon":
        table = cache / "gate_probe" / "dietswap_table.tsv"
        obs = cache / "gate_probe" / "dietswap_obs.tsv"
        if table.is_file() and obs.is_file():
            return {"kind": "amplicon_files", "table": str(table), "observations": str(obs),
                    "group_column": "group", "reference": "AFR", "target": "AAM", "skip_da": True}
    if modality == "scrna":
        # no built-in demo; upload required (keeps test honest: E2E uploads PBMC3k subset)
        pass
    raise HTTPException(status_code=400, detail="该模态没有可用的内置示例，请上传数据文件")


def _build_command(state: WebState, job: dict) -> tuple[list[str], Path, dict]:
    """Build the CLI command for a job. Returns (argv, delivery_dir, meta)."""
    modality = job["modality"]
    run_dir = Path(job["run_dir"])
    delivery = run_dir / "delivery"
    work = run_dir / "work"
    work.mkdir(parents=True, exist_ok=True)
    py = state.python_exe
    base = [py, "-m", "omicsflow"]
    opts = job.get("options") or {}
    name = _safe_name(job.get("name") or job["id"])
    if job.get("source") == "builtin":
        info = _resolve_builtin(state, modality, job.get("builtin"))
        kind = info["kind"]
        if kind == "rnaseq_demo":
            return base + ["demo", "--out", str(delivery), "--work", str(work)], delivery, {"builtin": "rnaseq_demo"}
        if kind == "spatial_h5ad":
            cmd = base + ["spatial", "--input", info["input"], "--out", str(delivery),
                          "--name", info["name"], "--n-clusters", str(info.get("n_clusters", 7))]
            if info.get("cluster_key"):
                cmd += ["--cluster-key", info["cluster_key"]]
            return cmd, delivery, {"builtin": job.get("builtin")}
        if kind == "amplicon_files":
            cmd = base + ["amplicon", "--table", info["table"], "--observations", info["observations"],
                          "--out", str(delivery), "--group-column", info.get("group_column", "group"),
                          "--reference", info.get("reference", ""), "--target", info.get("target", "")]
            if info.get("skip_da") or opts.get("skip_da"):
                cmd += ["--skip-da"]
            return cmd, delivery, {"builtin": "amplicon_dietswap"}
    upload_dir = state.workspace / "uploads" / str(job.get("upload_id") or "")
    if not upload_dir.is_dir():
        raise RuntimeError("上传目录不存在（上传文件可能已清理）")
    files = sorted(p.name for p in upload_dir.iterdir() if p.is_file())
    det = _detect_modality(upload_dir, files)
    if modality == "scrna":
        mtx_names = [f for f in files if f.lower().endswith(("matrix.mtx", "matrix.mtx.gz"))]
        h5ad = [f for f in files if f.lower().endswith(".h5ad")]
        h5 = [f for f in files if f.lower().endswith((".h5", ".hdf5"))]
        obs_candidates = [f for f in files if f.lower().endswith((".tsv", ".csv")) and f not in mtx_names]
        if mtx_names:
            input_path = upload_dir
            # 10x directory expects exact names; uploaded files are stored flat -> OK
        elif h5ad:
            input_path = upload_dir / h5ad[0]
        elif h5:
            input_path = upload_dir / h5[0]
        else:
            raise RuntimeError("单细胞输入缺少 matrix.mtx/features/barcodes 或 .h5ad/.h5：" + ", ".join(files))
        cmd = base + ["scrna", "--input", str(input_path), "--out", str(delivery), "--name", name,
                      "--seed", str(int(opts.get("seed") or 123)),
                      "--organism", str(opts.get("organism") or "human")]
        if opts.get("subsample"):
            cmd += ["--subsample", str(int(opts["subsample"]))]
        if opts.get("skip_tsne") or not opts.get("do_tsne", True):
            cmd += ["--no-tsne"]
        if opts.get("no_enrichment"):
            cmd += ["--no-enrichment"]
        obs_file = None
        if opts.get("observations_file"):
            cand = upload_dir / Path(str(opts["observations_file"])).name
            if cand.is_file():
                obs_file = cand
        elif len(obs_candidates) == 1 and obs_candidates[0].lower().find("observ") >= 0:
            obs_file = upload_dir / obs_candidates[0]
        if obs_file is not None:
            cmd += ["--observations", str(obs_file)]
        for key, flag in (("group_column", "--group-column"), ("sample_column", "--sample-column"),
                          ("batch_column", "--batch-column"), ("reference", "--reference"),
                          ("target", "--target")):
            if opts.get(key):
                cmd += [flag, str(opts[key])]
        return cmd, delivery, {"input_format": "upload", "files": files}
    if modality == "spatial":
        h5ad = [f for f in files if f.lower().endswith(".h5ad")]
        if h5ad:
            input_path = upload_dir / h5ad[0]
        elif any(f.lower().endswith((".h5", ".hdf5")) for f in files):
            # Visium outs style upload: needs spatial dir; try upload dir as outs
            input_path = upload_dir
        else:
            raise RuntimeError("空间转录组输入需要 Visium outs 目录或 .h5ad")
        cmd = base + ["spatial", "--input", str(input_path), "--out", str(delivery), "--name", name,
                      "--n-clusters", str(int(opts.get("n_clusters") or 7))]
        if opts.get("cluster_key"):
            cmd += ["--cluster-key", str(opts["cluster_key"])]
        if opts.get("subsample"):
            cmd += ["--subsample", str(int(opts["subsample"]))]
        return cmd, delivery, {"input_format": "upload", "files": files}
    if modality == "rnaseq":
        counts = det.get("details", {}).get("counts") or str(opts.get("counts_file") or "")
        samplesheet = det.get("details", {}).get("samplesheet") or str(opts.get("samplesheet_file") or "")
        if not counts or not samplesheet:
            raise RuntimeError("RNA-seq 上传需要计数矩阵 TSV 与样本表 TSV（样本表含 sample 列）")
        proj_dir = work / "project"
        init_cmd = base + ["project", "init", "--dir", str(proj_dir), "--name", name,
                           "--counts", str(upload_dir / counts), "--samplesheet", str(upload_dir / samplesheet), "--yes"]
        run_cmd = base + ["project", "run", "--dir", str(proj_dir)]
        # execute init immediately, then run in job thread; return a shell chained command via python? We run init before.
        env = dict(os.environ, PYTHONPATH=str(state.repo_root))
        proc = subprocess.run(init_cmd, cwd=str(state.repo_root), env=env, capture_output=True, text=True, timeout=120)
        if proc.returncode != 0:
            raise RuntimeError("project init 失败：" + (proc.stderr or proc.stdout)[-500:])
        # locate delivery path later; return project run and a sentinel delivery path under work
        return run_cmd, delivery, {"project_dir": str(proj_dir), "find_delivery_under": str(proj_dir)}
    if modality == "amplicon":
        table = det.get("details", {}).get("amplicon_table") or str(opts.get("table_file") or "")
        obs = det.get("details", {}).get("observations") or str(opts.get("observations_file") or "")
        if not table or not obs:
            raise RuntimeError("16S 上传需要物种计数表 TSV（首列 feature_id）与样本表 TSV（sample/group 列）")
        cmd = base + ["amplicon", "--table", str(upload_dir / table), "--observations", str(upload_dir / obs),
                      "--out", str(delivery), "--group-column", str(opts.get("group_column") or "group")]
        if opts.get("reference"):
            cmd += ["--reference", str(opts["reference"])]
        if opts.get("target"):
            cmd += ["--target", str(opts["target"])]
        if opts.get("skip_da"):
            cmd += ["--skip-da"]
        return cmd, delivery, {"input_format": "upload", "files": files}
    raise RuntimeError(f"模态 {modality} 暂未接入 Web 工作台执行器")


def _find_delivery(root: Path) -> Path | None:
    # prefer top-level delivery.json
    direct = root / "delivery.json"
    if direct.is_file():
        return root
    for p in sorted(root.rglob("delivery.json")):
        if p.is_file():
            return p.parent
    return None


def _stage_progress(modality: str, delivery: Path) -> dict:
    stages = STAGES.get(modality, ["运行中"])
    probes = STAGE_PROBES.get(modality, [])
    done = 0
    for probe in probes:
        if (delivery / probe).exists():
            done += 1
        else:
            break
    # also count newly created numbered directories for scrna/spatial
    if modality in ("scrna", "spatial") and delivery.is_dir():
        dirs = {p.name for p in delivery.iterdir() if p.is_dir() and p.name[:2].isdigit()}
        done = max(done, min(len(stages) - 1, len(dirs)))
    done = min(done, len(stages))
    label = stages[min(done, len(stages) - 1)] if done < len(stages) else stages[-1]
    return {"stages": stages, "stage_index": done, "stage_total": len(stages), "label": label}


def _summarize_result(delivery: Path, modality: str) -> dict:
    summary = _read_json(delivery / "summary.json", {}) or {}
    qc = _read_json(delivery / "qc.json", {}) or {}
    verify = None
    for p in _find_files(delivery, "verify_report.json"):
        data = _read_json(p, {})
        if isinstance(data, dict) and data.get("summary"):
            verify = data
            break
    ref = None
    for p in _find_files(delivery, "engine_reference.json"):
        ref = _read_json(p, {})
        break
    # figures
    figures: list[dict] = []
    manifest_by_path: dict[str, dict] = {}
    for mf in _find_files(delivery, "figures_manifest.json"):
        data = _read_json(mf, [])
        if isinstance(data, list):
            for item in data:
                if isinstance(item, dict) and item.get("path"):
                    manifest_by_path[str(item["path"])] = item
    pngs = _find_files(delivery, "*.png")
    pngs_sorted = sorted(pngs, key=lambda p: p.relative_to(delivery).as_posix())
    for p in pngs_sorted:
        rel = p.relative_to(delivery).as_posix()
        m = manifest_by_path.get(rel) or manifest_by_path.get(p.name) or {}
        figures.append({
            "path": rel, "name": p.name,
            "title_zh": m.get("title_zh") or m.get("title") or p.stem,
            "title_en": m.get("title_en") or p.stem,
            "caption_zh": m.get("caption_zh") or "",
            "caption_en": m.get("caption_en") or "",
            "how_to_read_zh": m.get("how_to_read_zh") or m.get("caption_zh") or "",
            "how_to_read_en": m.get("how_to_read_en") or m.get("caption_en") or "",
            "id": m.get("id") or p.stem,
            "type": m.get("type") or "",
        })
    # report candidates
    report = None
    for cand in ("99.Report/report.html", "report.html", "6.Report/report.html",
                 "99.Report/report_en.html", "6.Report/report_en.html"):
        if (delivery / cand).is_file():
            report = cand
            break
    if report is None:
        hits = _find_files(delivery, "report*.html")
        if hits:
            report = hits[0].relative_to(delivery).as_posix()
    # md5 / sha256 integrity
    md5_info = {"present": False, "ok": None, "checked": 0, "mismatch": []}
    md5_path = delivery / "MD5.txt"
    if md5_path.is_file():
        md5_info["present"] = True
        md5_info["ok"] = True
        for line in md5_path.read_text(encoding="utf-8", errors="replace").splitlines():
            parts = line.split("  ", 1)
            if len(parts) != 2:
                continue
            digest, rel = parts
            fp = delivery / rel
            md5_info["checked"] += 1
            # 32 位摘要为 MD5；旧交付包的清单是 64 位 SHA-256
            if not fp.is_file() or (md5_file(fp) if len(digest) == 32 else _sha256_file(fp)) != digest:
                md5_info["ok"] = False
                if len(md5_info["mismatch"]) < 10:
                    md5_info["mismatch"].append(rel)
    deviations = []
    for key in ("deviations",):
        if isinstance(summary.get(key), list):
            deviations = summary[key]
    return {
        "summary": summary, "qc": qc, "verify": verify, "reference": ref,
        "figures": figures, "report_path": report, "md5": md5_info,
        "n_figures": len(figures), "deviations": deviations,
    }


def _tree(delivery: Path, max_depth: int = 4, depth: int = 0) -> list[dict]:
    out: list[dict] = []
    try:
        items = sorted(delivery.iterdir(), key=lambda p: (p.is_file(), p.name))
    except Exception:
        return out
    for p in items:
        if p.is_symlink() or p.name.startswith("."):
            continue
        rel = p.relative_to(delivery).as_posix()
        if p.is_dir():
            node = {"name": p.name, "path": rel, "type": "dir", "children": []}
            if depth < max_depth:
                node["children"] = _tree(p, max_depth, depth + 1)
            out.append(node)
        elif p.is_file():
            out.append({"name": p.name, "path": rel, "type": "file", "size": p.stat().st_size})
    return out


def _read_table_preview(path: Path, max_rows: int = 120) -> dict:
    suf = path.suffix.lower()
    with open(path, "r", encoding="utf-8", errors="replace", newline="") as fh:
        sample = fh.read(4096)
    fh.seek(0) if False else None
    delim = "\t" if (path.suffix.lower() not in (".csv",) and ("\t" in sample or path.suffix.lower() in (".tsv", ".gz"))) else ","
    if path.suffix.lower() == ".csv":
        delim = ","
    if path.suffix.lower() == ".gz":
        import gzip
        fh = gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    else:
        fh = open(path, "r", encoding="utf-8", errors="replace", newline="")
    rows: list[list[str]] = []
    header: list[str] = []
    try:
        reader = csv.reader(fh, delimiter=delim)
        for i, row in enumerate(reader):
            if i == 0:
                header = row
            elif i <= max_rows:
                rows.append(row)
            else:
                break
    finally:
        fh.close()
    return {"header": header, "rows": rows, "n_rows_shown": len(rows), "truncated": len(rows) >= max_rows}


def _plotdata(delivery: Path) -> dict | None:
    clusters = delivery / "05.DimReduction_Clustering" / "clusters.tsv"
    if clusters.is_file():
        pts = []
        with open(clusters, "r", encoding="utf-8", errors="replace") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for i, row in enumerate(rd):
                if i >= 120000:
                    break
                try:
                    pts.append({"x": float(row.get("umap_1")), "y": float(row.get("umap_2")),
                                "c": str(row.get("cluster", "")), "cell_type": str(row.get("cell_type", ""))})
                except Exception:
                    continue
        return {"kind": "umap", "title": "UMAP（按簇着色 / coloured by cluster）", "points": pts,
                "x_label": "UMAP-1", "y_label": "UMAP-2"}
    dom = delivery / "04.Clustering_SpatialDomains" / "spatial_domains.tsv"
    if dom.is_file():
        pts = []
        with open(dom, "r", encoding="utf-8", errors="replace") as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            for row in rd:
                try:
                    pts.append({"x": float(row.get("x")), "y": float(row.get("y")),
                                "c": str(row.get("spatial_cluster", row.get("cluster", "")))})
                except Exception:
                    continue
        return {"kind": "spatial", "title": "空间域（按域着色 / spatial domains）", "points": pts,
                "x_label": "x", "y_label": "y"}
    return None


def _interactive_html(title: str, data: dict, plotly_js: str | None) -> str:
    title_html = html.escape(str(title), quote=True)
    data_json = json.dumps(data.get("points", []), ensure_ascii=False).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    labels_json = json.dumps({"x_label": data.get("x_label", "x"), "y_label": data.get("y_label", "y"),
                              "title": str(title)}, ensure_ascii=False).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    if plotly_js is None:
        plotly_js = "/* Plotly.js not found locally; interactive chart requires built frontend assets */"
    return f"""<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><title>{title_html}</title>
<style>body{{font-family:Georgia,'Songti SC',serif;margin:2rem;background:#fbf9f4;color:#1b1b1b}}#plot{{width:100%;height:78vh}}</style>
<script>{plotly_js}</script></head><body><h1>{title_html}</h1><div id="plot"></div>
<script>const POINTS={data_json}; const META={labels_json}; const DATA={{points:POINTS, ...META}};
const colors={{}}; const palette=['#8c2f1b','#1f4e3d','#31566b','#a67c2e','#5a4a7a','#3d6b5d','#9a4a3a','#4f5a33','#7a6046','#2f5d50','#8b3a62','#556b2f','#b07030','#3a506b','#6b4e3d','#2e6f73'];
const cats=[...new Set(DATA.points.map(p=>p.c))]; cats.forEach((c,i)=>colors[c]=palette[i%palette.length]);
const traces=cats.map(c=>{{const pts=DATA.points.filter(p=>p.c===c); return {{x:pts.map(p=>p.x),y:pts.map(p=>p.y),mode:'markers',type: DATA.points.length>50000?'scattergl':'scatter',name:c,marker:{{size:4,color:colors[c],opacity:0.8}}}}}});
Plotly.newPlot('plot',traces,{{title:DATA.title,xaxis:{{title:DATA.x_label}},yaxis:{{title:DATA.y_label}},paper_bgcolor:'#fbf9f4',plot_bgcolor:'#fbf9f4',margin:{{l:50,r:20,t:50,b:50}},legend:{{orientation:'h'}}}},{{responsive:true,displaylogo:false}});
</script></body></html>"""


def create_app(workspace: str | Path | None = None, repo_root: str | Path | None = None,
               python_exe: str | None = None) -> FastAPI:
    repo = Path(repo_root).resolve() if repo_root else REPO_ROOT
    ws = Path(workspace).resolve() if workspace else Path(
        os.environ.get("OMICSFLOW_WEB_WORKSPACE", str(repo / ".cache" / "web_workbench"))).resolve()
    py = python_exe or os.environ.get("OMICSFLOW_WEB_PYTHON") or sys.executable
    state = WebState(ws, repo, py)

    app = FastAPI(title="OmicsFlow 本机工作台", version=__version__)
    app.state.web = state

    def _get_job(run_id: str) -> dict:
        job = state.runs.get(run_id)
        if not job:
            raise HTTPException(status_code=404, detail="run not found")
        return job

    def _update(run_id: str, **kw: Any) -> None:
        with state.lock:
            if run_id in state.runs:
                state.runs[run_id].update(kw)
                state.save()

    @app.get("/api/health")
    def health() -> dict:
        return {"status": "ok", "service": "omicsflow-web", "version": __version__,
                "local_only": True, "host": "127.0.0.1", "workspace": str(ws),
                "modalities": [m["id"] for m in MODALITIES]}

    @app.get("/api/meta")
    def meta() -> dict:
        return {"version": __version__, "modalities": MODALITIES, "stages": STAGES,
                "local_only_note_zh": "数据全程留在本机（127.0.0.1），不上传云端。",
                "local_only_note_en": "All data stays on this machine (127.0.0.1); nothing is uploaded."}

    @app.get("/api/projects")
    def projects() -> dict:
        with state.lock:
            runs = sorted(state.runs.values(), key=lambda r: r.get("created_at", ""), reverse=True)
        return {"runs": runs}

    @app.get("/api/projects/{run_id}")
    def project_get(run_id: str) -> dict:
        return _get_job(run_id)

    MAX_UPLOAD_BYTES = 512 * 1024 * 1024  # 512 MiB total per upload; clear 413 instead of filling disk

    @app.post("/api/upload", response_model=UploadResponse)
    async def upload(files: list[UploadFile] | None = File(None)) -> UploadResponse:
        if not files:
            raise HTTPException(status_code=400, detail="未选择文件")
        uid = uuid.uuid4().hex[:10]
        dest = state.workspace / "uploads" / uid
        dest.mkdir(parents=True, exist_ok=True)
        names: list[str] = []
        total = 0
        for f in files:
            raw_name = Path(f.filename or "file.bin").name
            safe = re.sub(r"[^A-Za-z0-9_.\-\u4e00-\u9fff]+", "_", raw_name)[:160] or "file.bin"
            # keep canonical 10x names lower-case matching engine expectations
            low = safe.lower()
            if "matrix.mtx" in low:
                safe = "matrix.mtx" + (".gz" if low.endswith(".gz") else "")
            elif "features.tsv" in low:
                safe = "features.tsv" + (".gz" if low.endswith(".gz") else "")
            elif "genes.tsv" in low:
                safe = "genes.tsv" + (".gz" if low.endswith(".gz") else "")
            elif "barcodes.tsv" in low:
                safe = "barcodes.tsv" + (".gz" if low.endswith(".gz") else "")
            size_hint = getattr(f, "size", None)
            if size_hint is not None and total + int(size_hint) > MAX_UPLOAD_BYTES:
                shutil.rmtree(dest, ignore_errors=True)
                raise HTTPException(status_code=413, detail=f"上传总大小超过上限（{MAX_UPLOAD_BYTES // (1024 * 1024)} MB）")
            target = dest / safe
            with open(target, "wb") as fh:
                while True:
                    chunk = await f.read(1024 * 1024)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > MAX_UPLOAD_BYTES:
                        fh.close()
                        shutil.rmtree(dest, ignore_errors=True)
                        raise HTTPException(status_code=413, detail=f"上传总大小超过上限（{MAX_UPLOAD_BYTES // (1024 * 1024)} MB）")
                    fh.write(chunk)
            names.append(safe)
        return UploadResponse(upload_id=uid, files=names, bytes=total)

    @app.post("/api/detect")
    def detect(req: DetectRequest) -> dict:
        if not req.upload_id:
            raise HTTPException(status_code=400, detail="缺少 upload_id")
        if not _valid_upload_id(req.upload_id):
            raise HTTPException(status_code=400, detail="非法 upload_id")
        d = state.workspace / "uploads" / req.upload_id
        if not d.is_dir():
            raise HTTPException(status_code=404, detail="上传目录不存在")
        files = sorted(p.name for p in d.iterdir() if p.is_file())
        det = _detect_modality(d, files)
        if req.modality:
            det["selected_modality"] = req.modality
        return det

    @app.post("/api/estimate")
    def estimate(req: RunRequest) -> dict:
        mod = next((m for m in MODALITIES if m["id"] == req.modality), None)
        if not mod:
            raise HTTPException(status_code=400, detail="未知模态")
        base = {"scrna": (45, 1.5), "spatial": (80, 2.0), "rnaseq": (45, 1.2),
                "amplicon": (30, 0.8), "metabolomics": (30, 0.8)}.get(req.modality, (60, 1.5))
        notes = []
        if req.modality == "scrna":
            notes.append("单细胞：若存在多组样本，差异表达仅用伪批量（pseudobulk），禁止把每个细胞当重复。")
            if not (req.options or {}).get("group_column"):
                notes.append("未指定分组列：仅做聚类/注释/描述性 marker，不做组间显著性检验。")
        if req.modality == "spatial":
            notes.append("配体受体分析为探索性；无单细胞参考时不做去卷积并如实写明。")
        return {"modality": req.modality, "estimated_seconds": base[0],
                "estimated_memory_gib": base[1], "budget_note": mod["budget_zh"],
                "notes": notes, "local_only": True}

    def _exec_run(run_id: str) -> None:
        with state.lock:
            job = state.runs.get(run_id)
        if not job:
            return
        if job.get("status") == "cancelled" or job.get("cancel_requested"):
            return
        run_dir = Path(job["run_dir"])
        log_path = run_dir / "run.log"
        try:
            _update(run_id, status="running", started_at=_now(), progress=_stage_progress(job["modality"], Path(job["delivery_dir"])))
            argv, delivery, meta = _build_command(state, job)
            env = dict(os.environ)
            env["PYTHONPATH"] = str(repo) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
            env.setdefault("PYTHONUNBUFFERED", "1")
            with open(log_path, "ab") as logf:
                logf.write(("\n$ " + " ".join(argv) + "\n").encode("utf-8"))
                logf.flush()
                proc = subprocess.Popen(argv, cwd=str(repo), env=env, stdout=logf, stderr=subprocess.STDOUT,
                                        stdin=subprocess.DEVNULL)
                with state.lock:
                    cur = state.runs.get(run_id, {})
                    cancelled = cur.get("status") == "cancelled" or cur.get("cancel_requested")
                    state.procs[run_id] = proc
                if cancelled:
                    proc.terminate()
                    try:
                        proc.wait(timeout=5)
                    except Exception:
                        proc.kill()
                    state.procs.pop(run_id, None)
                    _update(run_id, status="cancelled", finished_at=_now(), error="用户中止运行")
                    return
                start = time.time()
                while proc.poll() is None:
                    _update(run_id, seconds=round(time.time() - start, 1),
                            progress=_stage_progress(job["modality"], delivery))
                    time.sleep(0.4)
                rc = proc.returncode
                state.procs.pop(run_id, None)
            elapsed = round(time.time() - start, 1)
            # 取消竞态：cancel_run 可能已终止子进程并把运行标为 cancelled，post-mortem 不得覆盖为 failed
            with state.lock:
                cur = state.runs.get(run_id, {})
                was_cancelled = cur.get("status") == "cancelled" or bool(cur.get("cancel_requested"))
            if was_cancelled:
                _update(run_id, status="cancelled", exit_code=rc, finished_at=_now(), seconds=elapsed,
                        cancel_requested=True, error="用户中止运行")
                return
            # locate delivery (project run writes it under project dir)
            target_delivery = delivery
            if not (target_delivery / "delivery.json").is_file() and meta.get("find_delivery_under"):
                found = _find_delivery(Path(meta["find_delivery_under"]))
                if found:
                    target_delivery = found
            if rc != 0:
                tail = log_path.read_text(encoding="utf-8", errors="replace").splitlines()[-25:]
                # 不把内部命令行（含本机绝对路径）带进用户可见的失败信息
                tail = [ln for ln in tail if not ln.startswith("$ ")]
                _update(run_id, status="failed", exit_code=rc, finished_at=_now(), seconds=elapsed,
                        delivery_dir=str(target_delivery), error="\n".join(tail) or f"进程退出码 {rc}",
                        progress=_stage_progress(job["modality"], target_delivery))
                return
            if not target_delivery.is_dir():
                _update(run_id, status="failed", exit_code=rc, finished_at=_now(), seconds=elapsed,
                        error="运行结束但未找到交付目录", delivery_dir=str(target_delivery))
                return
            info = _summarize_result(target_delivery, job["modality"])
            _update(run_id, status="succeeded", exit_code=0, finished_at=_now(), seconds=elapsed,
                    delivery_dir=str(target_delivery), n_figures=info["n_figures"],
                    figures_count=info["n_figures"], report_path=info["report_path"],
                    md5=info["md5"], verify=info["verify"], reference=info["reference"],
                    qc=info["qc"], summary=info["summary"],
                    progress=_stage_progress(job["modality"], target_delivery))
        except Exception as exc:  # noqa: BLE001
            with state.lock:
                cur = state.runs.get(run_id, {})
                was_cancelled = cur.get("status") == "cancelled" or bool(cur.get("cancel_requested"))
            if was_cancelled:
                _update(run_id, status="cancelled", finished_at=_now(), cancel_requested=True, error="用户中止运行")
            else:
                _update(run_id, status="failed", finished_at=_now(),
                        error=f"{type(exc).__name__}: {exc}")
        finally:
            state.procs.pop(run_id, None)

    @app.post("/api/runs")
    def create_run(req: RunRequest) -> dict:
        if req.modality not in {m["id"] for m in MODALITIES}:
            raise HTTPException(status_code=400, detail="未知模态")
        if req.source not in ("upload", "builtin"):
            raise HTTPException(status_code=400, detail="未知 source")
        if req.source == "upload" and not req.upload_id:
            raise HTTPException(status_code=400, detail="缺少 upload_id")
        if req.source == "upload":
            if not _valid_upload_id(req.upload_id):
                raise HTTPException(status_code=400, detail="非法 upload_id")
            up = state.workspace / "uploads" / req.upload_id
            if not up.is_dir():
                raise HTTPException(status_code=404, detail="上传目录不存在")
        run_id = uuid.uuid4().hex[:8]
        run_dir = state.workspace / "runs" / run_id
        (run_dir).mkdir(parents=True, exist_ok=True)
        job = {
            "id": run_id, "name": (req.name or f"{req.modality}-{run_id}").strip()[:80],
            "modality": req.modality, "source": req.source, "upload_id": req.upload_id,
            "builtin": req.builtin, "options": req.options or {},
            "status": "queued", "created_at": _now(), "started_at": None, "finished_at": None,
            "seconds": None, "exit_code": None, "run_dir": str(run_dir),
            "delivery_dir": str(run_dir / "delivery"), "log_path": str(run_dir / "run.log"),
            "error": None, "n_figures": None,
            "progress": _stage_progress(req.modality, run_dir / "delivery"),
        }
        with state.lock:
            state.runs[run_id] = job
            state.save()
        state.executor.submit(_exec_run, run_id)
        return job

    @app.get("/api/runs/{run_id}")
    def get_run(run_id: str) -> dict:
        job = dict(_get_job(run_id))
        delivery = Path(job.get("delivery_dir") or "")
        if job.get("status") == "running":
            job["progress"] = _stage_progress(job["modality"], delivery)
        if (job.get("status") in ("queued", "running")) and not delivery.exists():
            job["progress"] = _stage_progress(job["modality"], delivery)
        return job

    @app.post("/api/runs/{run_id}/cancel")
    def cancel_run(run_id: str) -> dict:
        job = _get_job(run_id)
        proc = state.procs.get(run_id)
        if proc and proc.poll() is None:
            proc.terminate()
            try:
                proc.wait(timeout=5)
            except Exception:
                proc.kill()
            _update(run_id, status="cancelled", finished_at=_now(), cancel_requested=True, error="用户中止运行")
            return {"ok": True, "status": "cancelled"}
        if job.get("status") in ("queued", "running"):
            _update(run_id, status="cancelled", finished_at=_now(), cancel_requested=True,
                    error="用户中止运行")
            return {"ok": True, "status": "cancelled"}
        return {"ok": False, "status": job.get("status")}

    @app.get("/api/runs/{run_id}/logs")
    def logs(run_id: str, offset: int = 0) -> dict:
        job = _get_job(run_id)
        p = Path(job.get("log_path") or "")
        text = p.read_text(encoding="utf-8", errors="replace") if p.is_file() else ""
        return {"lines": text.splitlines()[offset:], "total": len(text.splitlines()),
                "status": job.get("status")}

    @app.get("/api/runs/{run_id}/logs/stream")
    async def logs_stream(run_id: str) -> StreamingResponse:
        _get_job(run_id)
        async def gen():
            sent = 0
            idle = 0
            while True:
                job = state.runs.get(run_id, {})
                p = Path(job.get("log_path") or "")
                text = p.read_text(encoding="utf-8", errors="replace") if p.is_file() else ""
                lines = text.splitlines()
                for line in lines[sent:]:
                    yield f"event: log\ndata: {json.dumps({'line': line}, ensure_ascii=False)}\n\n"
                sent = len(lines)
                yield "event: status\ndata: " + json.dumps({
                    "status": job.get("status"), "progress": job.get("progress"),
                    "seconds": job.get("seconds"), "error": job.get("error")}, ensure_ascii=False) + "\n\n"
                if job.get("status") in ("succeeded", "failed", "cancelled"):
                    break
                await asyncio.sleep(0.5)
                idle += 1
                if idle > 3600:
                    break
        return StreamingResponse(gen(), media_type="text/event-stream")

    @app.get("/api/runs/{run_id}/result")
    def result(run_id: str) -> dict:
        job = _get_job(run_id)
        delivery = Path(job.get("delivery_dir") or "")
        if not delivery.is_dir():
            raise HTTPException(status_code=409, detail="交付目录尚未生成（运行未完成或失败）")
        info = _summarize_result(delivery, job["modality"])
        tables = []
        for pat in ("*.tsv", "*.csv", "*.tsv.gz"):
            for p in _find_files(delivery, pat):
                rel = p.relative_to(delivery).as_posix()
                if rel.startswith("figures/"):
                    continue
                if len(tables) >= 80:
                    break
                tables.append({"path": rel, "name": p.name, "bytes": p.stat().st_size})
        # dedupe
        seen = set(); tables2 = []
        for t in tables:
            if t["path"] not in seen:
                seen.add(t["path"]); tables2.append(t)
        figs = []
        for f in info["figures"]:
            from urllib.parse import quote
            f = dict(f)
            f["url"] = f"/api/runs/{run_id}/file/{quote(f['path'])}"
            figs.append(f)
        report_url = None
        if info["report_path"]:
            from urllib.parse import quote
            report_url = f"/api/runs/{run_id}/file/{quote(info['report_path'])}"
        return {"run": job, **{k: info[k] for k in ("summary", "qc", "verify", "reference", "md5", "deviations")},
                "figures": figs, "report_url": report_url, "tables": tables2,
                "tree": _tree(delivery), "has_plotdata": _plotdata(delivery) is not None,
                "download_url": f"/api/runs/{run_id}/download"}

    @app.get("/api/runs/{run_id}/plotdata")
    def plotdata(run_id: str) -> dict:
        job = _get_job(run_id)
        d = _plotdata(Path(job.get("delivery_dir") or ""))
        if not d:
            raise HTTPException(status_code=404, detail="该交付包没有可交互坐标表")
        return d

    @app.get("/api/runs/{run_id}/plotdata.html", response_class=HTMLResponse)
    def plotdata_html(run_id: str) -> HTMLResponse:
        job = _get_job(run_id)
        d = _plotdata(Path(job.get("delivery_dir") or ""))
        if not d:
            raise HTTPException(status_code=404, detail="该交付包没有可交互坐标表")
        plotly = None
        for cand in (repo / "web" / "node_modules" / "plotly.js-dist-min" / "plotly.min.js",
                     repo / "web" / "dist" / "plotly.min.js"):
            if cand.is_file():
                plotly = cand.read_text(encoding="utf-8", errors="replace")
                break
        if plotly is None:
            try:
                import plotly as _pl
                cand = Path(_pl.__file__).parent / "package_data" / "plotly.min.js"
                if cand.is_file():
                    plotly = cand.read_text(encoding="utf-8", errors="replace")
            except Exception:
                pass
        return HTMLResponse(_interactive_html(str(job.get("name") or run_id), d, plotly))

    @app.get("/api/runs/{run_id}/tables/{rel:path}")
    def table_preview(run_id: str, rel: str, limit: int = Query(120, ge=1, le=500)) -> dict:
        job = _get_job(run_id)
        delivery = Path(job.get("delivery_dir") or "").resolve()
        p = (delivery / rel).resolve()
        if not str(p).startswith(str(delivery) + os.sep) or not p.is_file():
            raise HTTPException(status_code=404, detail="文件不存在")
        return _read_table_preview(p, max_rows=limit)

    @app.get("/api/runs/{run_id}/file/{rel:path}")
    def serve_file(run_id: str, rel: str, download: int = 0):
        job = _get_job(run_id)
        delivery = Path(job.get("delivery_dir") or "").resolve()
        p = (delivery / rel).resolve()
        if not str(p).startswith(str(delivery) + os.sep) or not p.is_file():
            raise HTTPException(status_code=404, detail="文件不存在")
        media = None
        low = p.name.lower()
        if low.endswith(".html"): media = "text/html; charset=utf-8"
        elif low.endswith(".png"): media = "image/png"
        elif low.endswith(".pdf"): media = "application/pdf"
        elif low.endswith(".json"): media = "application/json"
        elif low.endswith(".tsv") or low.endswith(".csv"): media = "text/plain; charset=utf-8"
        return FileResponse(p, media_type=media, filename=p.name if download else None)

    @app.get("/api/runs/{run_id}/download")
    def download(run_id: str):
        job = _get_job(run_id)
        delivery = Path(job.get("delivery_dir") or "")
        if not delivery.is_dir():
            raise HTTPException(status_code=409, detail="交付目录不存在")
        run_dir = Path(job["run_dir"])
        zip_path = run_dir / f"{_safe_name(job.get('name') or run_id)}_delivery.zip"
        if not zip_path.is_file():
            tmp = zip_path.with_suffix(".tmp")
            with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                for p in sorted(delivery.rglob("*")):
                    if p.is_file() and not p.is_symlink():
                        zf.write(p, p.relative_to(delivery).as_posix())
            tmp.replace(zip_path)
        h = _sha256_file(zip_path)
        return FileResponse(zip_path, media_type="application/zip",
                            filename=f"{_safe_name(job.get('name') or run_id)}_delivery.zip",
                            headers={"X-Zip-SHA256": h})

    @app.get("/api/compat")
    def compat() -> dict:
        for cand in (repo / "docs" / "delivery_layout.json",
                     repo / "omicsflow" / "web" / "compat.json"):
            data = _read_json(cand)
            if isinstance(data, dict) and data.get("items"):
                return data
        return {"items": [], "counts": {"yes": 0, "partial": 0, "no": 0}}

    @app.get("/api/settings")
    def settings() -> dict:
        pkgs = {}
        for name in ("scanpy", "anndata", "squidpy", "scrublet", "harmonypy", "pydeseq2",
                     "gseapy", "fastapi", "uvicorn", "plotly"):
            try:
                import importlib.metadata as md
                pkgs[name] = md.version(name)
            except Exception:
                pkgs[name] = None
        rver = None
        try:
            r = subprocess.run(["Rscript", "--version"], capture_output=True, text=True, timeout=10)
            rver = (r.stdout or r.stderr).strip().splitlines()[0] if (r.stdout or r.stderr) else None
        except Exception:
            pass
        return {"version": __version__, "python": platform.python_version(),
                "python_exe": state.python_exe, "repo_root": str(repo),
                "workspace": str(ws), "r_version": rver, "packages": pkgs,
                "local_only": True,
                "endpoints": ["/api/health", "/api/meta", "/api/projects", "/api/upload",
                              "/api/detect", "/api/runs", "/api/runs/{id}/result",
                              "/api/runs/{id}/download", "/api/compat", "/api/settings"]}

    # static frontend (built with Vite into web/dist)
    dist = repo / "web" / "dist"
    if dist.is_dir():
        app.mount("/", StaticFiles(directory=str(dist), html=True), name="frontend")
    else:
        @app.get("/")
        def root_placeholder() -> HTMLResponse:
            return HTMLResponse("<h1>OmicsFlow Web</h1><p>前端尚未构建：cd web &amp;&amp; npm install &amp;&amp; npm run build</p>")

    return app


app = create_app()
