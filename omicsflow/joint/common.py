"""Shared constants and helpers for the bulk + single-cell joint-analysis modality."""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

MODALITY = "joint"
DEFAULT_NAME = "pancreas_joint"
PACKAGE_ROOT = Path(__file__).resolve().parents[2]

# Numbered delivery layout (DELIVERY_LAYOUT.md, unified skeleton).
LEVELS = [
    "01.RawData",
    "02.Deconvolution",
    "03.KnownTruth",
    "04.BulkCellMapping",
    "05.PseudobulkDE",
    "98.SupFile",
    "99.Report",
]
LEVEL_META = {
    "01.RawData": (
        "输入数据来源、下载脚本与 SHA-256 哈希清单（公开原始数据不随包再分发）",
        "Input data provenance, download script and SHA-256 manifest (public raw data are not redistributed)",
    ),
    "02.Deconvolution": (
        "以单细胞为参考的 bulk 去卷积：MuSiC 主方法、BisqueRNA 副方法、组间差异与两方法一致性",
        "Bulk deconvolution with the single-cell reference: MuSiC (primary), BisqueRNA (secondary), group differences and method agreement",
    ),
    "03.KnownTruth": (
        "已知真值检验：用单细胞按已知比例合成 pseudo-bulk，评估比例还原误差（RMSE 与相关）",
        "Known-truth benchmark: pseudo-bulks synthesized from single cells with known proportions; recovery error (RMSE and correlation)",
    ),
    "04.BulkCellMapping": (
        "bulk 差异基因与细胞类型 marker 映射（decoupleR）",
        "Mapping bulk differentially expressed genes to cell-type markers (decoupleR)",
    ),
    "05.PseudobulkDE": (
        "muscat pseudo-bulk 差异分析（按样本×细胞类型聚合的单细胞计数）",
        "muscat pseudo-bulk differential expression (sample x cell-type aggregated single-cell counts)",
    ),
    "98.SupFile": (
        "方法学、软件版本、参数、第三方许可与 crosscheck 主张包",
        "Methods, software versions, parameters, third-party licences and crosscheck claims pack",
    ),
    "99.Report": (
        "中文报告、方法说明与图表索引",
        "Chinese report, method notes and figure index",
    ),
}

JOINT_GLOSSARY = [
    ["MuSiC", "多供体单细胞参考的加权非负最小二乘去卷积（主方法）。",
     "Weighted non-negative least squares deconvolution using a multi-donor single-cell reference (primary method)."],
    ["BisqueRNA", "基于参考的约束最小二乘去卷积（副方法，用于交叉核对）。",
     "Reference-based constrained least-squares deconvolution (secondary method for cross-checking)."],
    ["known-truth", "用单细胞按已知比例合成 pseudo-bulk，再跑同一流程，检验还原误差。",
     "Synthetic pseudo-bulks with known proportions built from single cells, passed through the same pipeline to measure recovery error."],
    ["pseudo-bulk", "把同一供体同一细胞类型的单细胞计数相加，形成带生物学重复的样本再做差异检验。",
     "Summing single-cell counts per donor x cell type to test differential expression with biological replicates."],
    ["decoupleR", "用 marker/TF 先验网络对基因集合打分，把 bulk 差异基因映射到细胞类型 marker。",
     "Scores gene sets against marker/regulon priors to map bulk differentially expressed genes to cell-type markers."],
    ["未包含", "本轮不做的分析（如 Scissor 表型相关亚群、BayesPrism）在报告中明确标注。",
     "Analyses not performed in this round (e.g. Scissor phenotype subpopulations, BayesPrism) are marked explicitly."],
]


class JointError(RuntimeError):
    def __init__(self, message: str, *, code: str = "E_JOINT"):
        super().__init__(message)
        self.code = code


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path: Path, obj) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return path


def read_json(path: Path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def fmt(value, decimals: int = 4) -> str:
    if value is None:
        return "NA"
    try:
        v = float(value)
    except (TypeError, ValueError):
        return str(value)
    if v != v:  # NaN
        return "NA"
    return f"{v:.{decimals}f}"


def sanitize_paths(obj, base: Path | None = None):
    """Replace absolute base paths with a relative placeholder (never leak home dirs)."""
    base = str(base or PACKAGE_ROOT.parent)
    if isinstance(obj, str):
        return obj.replace(base + "/", "").replace(base, ".")
    if isinstance(obj, list):
        return [sanitize_paths(x, base) for x in obj]
    if isinstance(obj, dict):
        return {k: sanitize_paths(v, base) for k, v in obj.items()}
    return obj


def run_r(script: str, args: list[str], *, timeout: int | None = None,
          log_path: Path | None = None) -> str:
    """Run an R script through the repository's external-volume wrapper (Rscript --vanilla)."""
    import subprocess
    wrapper = PACKAGE_ROOT / "scripts" / "omics_volume.py"
    script_path = Path(script)
    if not script_path.is_absolute():
        script_path = PACKAGE_ROOT / script_path
    cmd = ["python3", "-B", str(wrapper), "Rscript", "--vanilla", str(script_path), *args]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, cwd=str(PACKAGE_ROOT))
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text("$ " + " ".join(cmd) + "\n\n--- stdout ---\n" + proc.stdout
                            + "\n--- stderr ---\n" + proc.stderr, encoding="utf-8")
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip()[-2000:]
        raise JointError(f"R script failed ({proc.returncode}): {script}\n{tail}", code="E_JOINT_R")
    return proc.stdout
