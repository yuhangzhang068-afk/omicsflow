"""16S 扩增子下游分析：过滤、CLR、α/β 多样性、PERMANOVA/PERMDISP、多方法差异丰度共识与警示（OP 3.2–3.4）。

规则与阈值预登记在 ``docs/AMPLICON_RULES.md``。R 端四个差异丰度方法（ANCOM-BC2、MaAsLin2、LinDA、ALDEx2）
由 ``scripts/amplicon/run_da_methods.R`` 通过本机 ``Rscript`` 独立调用；OmicsFlow 不打包 GPL/AGPL 代码。
"""

from __future__ import annotations

import csv

import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

from .errors import OmicsFlowError, Severity

DA_METHODS = ("ancombc", "maaslin2", "linda", "aldex2")
DA_METHOD_LABELS = {
    "ancombc": "ANCOM-BC2 (ANCOMBC 2.14.0, Artistic-2.0)",
    "maaslin2": "MaAsLin2 (Maaslin2 1.26.0, MIT)",
    "linda": "LinDA (MicrobiomeStat 1.4, GPL-3)",
    "aldex2": "ALDEx2 1.44.0 (GPL >= 3)",
}
FILTER_MIN_TOTAL = 10
FILTER_MIN_PREVALENCE = 0.10
LOW_BIOMASS_READS = 1000
PERMUTATIONS_DEFAULT = 999
SEED_DEFAULT = 123
ALPHA_DA_DEFAULT = 0.10

WARNING_TEXTS = {
    "W_NO_NEGATIVE_CONTROL": (
        "未提供阴性对照（空白对照）：无法区分真实菌群信号与试剂/环境污染，所有物种检出与组间差异"
        "只能作为探索性结果，不应据此下强结论；建议补做采样空白与提取空白对照。"
    ),
    "W_LOW_BIOMASS": (
        "以下样本总读数低于 1000 reads，属于低生物量样本，易受污染与随机波动影响：{samples}；"
        "相关样本的结果不应单独作为结论依据。"
    ),
    "W_CONTAMINATION_SUSPECTED": (
        "阴性对照中检测到高相对丰度或高于生物学样本的类群：{features}；疑似试剂/环境污染，"
        "建议剔除或去污染后重分析，不宜直接解释其组间差异。"
    ),
    "W_DA_METHODS_FEW": (
        "可用的差异丰度方法少于 2 个（{methods}）：无法形成多方法共识，本次不给出共识阳性结果。"
    ),
}


class AmpliconError(OmicsFlowError, RuntimeError):
    code = "E_AMPLICON"
    severity = Severity.NEEDS_HUMAN
    hint = "检查物种计数表与样本表（见 docs/AMPLICON_RULES.md）"


def _r(x: float, digits: int = 4):
    if x is None or (isinstance(x, float) and (np.isnan(x) or np.isinf(x))):
        return None
    return round(float(x), digits)


def _resolve_rscript(rscript: str | None = None) -> str:
    candidate = rscript or os.environ.get("OMICSFLOW_RSCRIPT") or "Rscript"
    if os.path.sep in candidate:
        if not Path(candidate).exists():
            raise AmpliconError(f"找不到 Rscript：{candidate}", code="E_RSCRIPT_MISSING")
        return candidate
    found = shutil.which(candidate)
    if not found:
        raise AmpliconError(
            "未找到 Rscript，无法运行 ANCOM-BC2 / MaAsLin2 / LinDA / ALDEx2",
            code="E_RSCRIPT_MISSING",
            hint="安装 R 与四个 R 包，或用 --rscript 指定 Rscript 路径（见 docs/AMPLICON_RULES.md）",
        )
    return found


# --------------------------------------------------------------------------- 输入


def _reject_duplicate_columns(path: Path, sep: str) -> None:
    try:
        with open(path, encoding="utf-8", newline="") as handle:
            header = next(csv.reader(handle, delimiter=sep), [])
    except (UnicodeDecodeError, OSError) as exc:
        raise AmpliconError(f"{path.name} 读取失败：{exc}", code="E_AMPLICON_TABLE") from exc
    seen: set[str] = set()
    duplicated: list[str] = []
    for name in header:
        if name in seen and name not in duplicated:
            duplicated.append(name)
        seen.add(name)
    if duplicated:
        raise AmpliconError(f"{path.name} 列名重复：{', '.join(duplicated)}", code="E_AMPLICON_TABLE")


def load_counts(path: str | Path) -> tuple[pd.DataFrame, dict[str, str]]:
    """读取物种计数表：首列 feature_id，可选 taxonomy 列，其余为样本列。返回 (counts, taxonomy_map)。"""
    path = Path(path)
    if not path.exists():
        raise AmpliconError(f"物种计数表不存在：{path}", code="E_FILE_MISSING")
    sep = "\t" if path.suffix.lower() != ".csv" else ","
    try:
        df = pd.read_csv(path, sep=sep)
    except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, ValueError, OSError) as exc:
        raise AmpliconError(f"物种计数表读取失败（空文件/格式损坏/编码错误）：{exc}", code="E_AMPLICON_TABLE") from exc
    _reject_duplicate_columns(path, sep)
    if df.shape[1] < 2:
        raise AmpliconError("物种计数表至少要有 feature_id 列和 1 个样本列", code="E_AMPLICON_TABLE")
    first = df.columns[0]
    if first != "feature_id":
        df = df.rename(columns={first: "feature_id"})
    df["feature_id"] = df["feature_id"].astype(str)
    if df["feature_id"].duplicated().any():
        dup = df.loc[df["feature_id"].duplicated(), "feature_id"].tolist()[:5]
        raise AmpliconError(f"feature_id 有重复：{dup}", code="E_AMPLICON_TABLE")
    taxonomy: dict[str, str] = {}
    if "taxonomy" in df.columns:
        taxonomy = dict(zip(df["feature_id"], df["taxonomy"].fillna("").astype(str)))
        df = df.drop(columns=["taxonomy"])
    counts = df.set_index("feature_id")
    try:
        counts = counts.apply(pd.to_numeric, errors="raise").astype(float)
    except Exception as exc:  # noqa: BLE001
        raise AmpliconError(f"计数表含非数值单元格：{exc}", code="E_AMPLICON_TABLE") from exc
    arr = counts.to_numpy(dtype=float)
    if not np.isfinite(arr).all():
        raise AmpliconError("计数表含 NaN 或无穷值", code="E_AMPLICON_TABLE")
    if (arr < 0).any():
        raise AmpliconError("计数表含负数", code="E_AMPLICON_TABLE")
    if counts.sum().sum() <= 0 or counts.shape[0] == 0:
        raise AmpliconError("计数表总和为 0", code="E_AMPLICON_TABLE")
    return counts, taxonomy


def load_observations(path: str | Path, group_column: str | None = None) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        raise AmpliconError(f"样本表不存在：{path}", code="E_FILE_MISSING")
    sep = "\t" if path.suffix.lower() != ".csv" else ","
    try:
        meta = pd.read_csv(path, sep=sep, dtype=str)
    except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, ValueError, OSError) as exc:
        raise AmpliconError(f"样本表读取失败（空文件/格式损坏/编码错误）：{exc}", code="E_AMPLICON_OBS") from exc
    _reject_duplicate_columns(path, sep)
    if meta.shape[1] < 2:
        raise AmpliconError("样本表至少要有 sample 与 group 两列", code="E_AMPLICON_OBS")
    if meta.shape[0] == 0:
        raise AmpliconError("样本表没有样本行", code="E_AMPLICON_OBS")
    sample_col = "sample" if "sample" in meta.columns else meta.columns[0]
    if group_column is None:
        group_column = "group" if "group" in meta.columns else meta.columns[1]
    if group_column not in meta.columns:
        raise AmpliconError(f"样本表缺少分组列：{group_column}", code="E_AMPLICON_OBS")
    if meta[sample_col].isna().any() or meta[group_column].isna().any():
        raise AmpliconError("样本表 sample 或分组列有空值", code="E_AMPLICON_OBS")
    meta = meta.rename(columns={sample_col: "sample"})
    meta["sample"] = meta["sample"].astype(str)
    if meta["sample"].duplicated().any():
        raise AmpliconError("样本表 sample 列有重复", code="E_AMPLICON_OBS")
    meta = meta.set_index("sample")
    meta.attrs["group_column"] = group_column
    return meta


# --------------------------------------------------------------------------- 3.2 下游


def filter_features(counts: pd.DataFrame, min_total: int = FILTER_MIN_TOTAL,
                    min_prevalence: float = FILTER_MIN_PREVALENCE) -> pd.DataFrame:
    """保留总计数 ≥ min_total 且检出样本比例 ≥ min_prevalence 的 feature。"""
    totals = counts.sum(axis=1)
    prevalence = (counts > 0).mean(axis=1)
    keep = (totals >= min_total) & (prevalence >= min_prevalence)
    return counts.loc[keep]


def clr_transform(counts: pd.DataFrame, pseudocount: float = 0.5) -> pd.DataFrame:
    logged = np.log(counts.astype(float) + pseudocount)
    return logged - logged.mean(axis=0)


def alpha_diversity(counts: pd.DataFrame) -> pd.DataFrame:
    """每个样本：Observed、Shannon（自然对数）、Simpson（1 - Σp²）。"""
    rows = []
    for sample in counts.columns:
        x = counts[sample].to_numpy(dtype=float)
        x = x[x > 0]
        p = x / x.sum() if x.sum() > 0 else np.array([])
        shannon = float(-(p * np.log(p)).sum()) if p.size else 0.0
        simpson = float(1.0 - (p ** 2).sum()) if p.size else 0.0
        rows.append({"sample": sample, "observed": int(p.size),
                     "shannon": round(shannon, 4), "simpson": round(simpson, 4)})
    return pd.DataFrame(rows).set_index("sample")


def beta_distances(counts: pd.DataFrame) -> dict[str, np.ndarray]:
    """Bray-Curtis、Jaccard（二元）、Aitchison（CLR 欧氏距离）的样本间距离方阵。"""
    x = counts.T.to_numpy(dtype=float)  # samples × features
    clr = clr_transform(counts).T.to_numpy(dtype=float)
    return {
        "bray_curtis": squareform(pdist(x, metric="braycurtis")),
        "jaccard": squareform(pdist(x > 0, metric="jaccard")),
        "aitchison": squareform(pdist(clr, metric="euclidean")),
    }


def _permanova_stats(dist: np.ndarray, labels: np.ndarray) -> tuple[float, float]:
    n = len(labels)
    groups = np.unique(labels)
    k = len(groups)
    d2 = dist ** 2
    ss_total = float(d2.sum() / (2.0 * n))
    ss_within = 0.0
    for g in groups:
        idx = labels == g
        ng = int(idx.sum())
        if ng > 0:
            ss_within += float(d2[np.ix_(idx, idx)].sum() / (2.0 * ng))
    ss_between = ss_total - ss_within
    if ss_total <= 0:
        return 0.0, 0.0
    if ss_within <= 1e-15:
        return float("inf"), float(ss_between / ss_total)
    f = (ss_between / (k - 1)) / (ss_within / (n - k))
    return float(f), float(ss_between / ss_total)


def permanova(dist: np.ndarray, labels: list[str] | np.ndarray,
              permutations: int = PERMUTATIONS_DEFAULT, seed: int = SEED_DEFAULT,
              alpha: float = 0.05) -> dict:
    labels = np.asarray(labels)
    n = len(labels)
    groups = np.unique(labels)
    k = len(groups)
    if k < 2 or n - k <= 0:
        raise AmpliconError("PERMANOVA 需要至少 2 组且每组至少有样本、总样本数大于组数",
                            code="E_AMPLICON_GROUP")
    f_obs, r2 = _permanova_stats(dist, labels)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(int(permutations)):
        f_perm, _ = _permanova_stats(dist, rng.permutation(labels))
        if f_perm >= f_obs - 1e-12:
            ge += 1
    p = (1.0 + ge) / (int(permutations) + 1.0)
    return {
        "pseudo_f": _r(f_obs), "r2": _r(r2), "p_value": _r(p, 6),
        "permutations": int(permutations), "seed": int(seed),
        "alpha": float(alpha), "significant": bool(p < alpha),
        "n_samples": int(n), "n_groups": int(k),
        "group_sizes": {str(g): int((labels == g).sum()) for g in groups},
    }


def _pcoa_decompose(dist: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """PCoA 正/负特征值轴坐标（负轴用于 Lingoes 校正，与 vegan::betadisper 一致）。"""
    n = dist.shape[0]
    d2 = dist ** 2
    j = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * j @ d2 @ j
    vals, vecs = np.linalg.eigh(b)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:, order]
    tol = max(1e-10, float(abs(vals[0])) * 1e-10) if n else 1e-10
    pos = vals > tol
    neg = vals < -tol
    coords_pos = vecs[:, pos] * np.sqrt(vals[pos]) if pos.any() else np.zeros((n, 0))
    coords_neg = vecs[:, neg] * np.sqrt(-vals[neg]) if neg.any() else np.zeros((n, 0))
    return coords_pos, coords_neg


def _pcoa_coords(dist: np.ndarray) -> np.ndarray:
    coords_pos, _ = _pcoa_decompose(dist)
    return coords_pos if coords_pos.shape[1] else np.zeros((dist.shape[0], 1))


def _permdisp_f(dist_to_centroid: np.ndarray, labels: np.ndarray) -> float:
    groups = np.unique(labels)
    k = len(groups)
    n = len(labels)
    grand = dist_to_centroid.mean()
    ss_between = sum(int((labels == g).sum()) * (dist_to_centroid[labels == g].mean() - grand) ** 2
                     for g in groups)
    ss_within = sum(((dist_to_centroid[labels == g] - dist_to_centroid[labels == g].mean()) ** 2).sum()
                    for g in groups)
    if ss_within <= 1e-15:
        return 0.0 if ss_between <= 1e-15 else float("inf")
    return float((ss_between / (k - 1)) / (ss_within / (n - k)))


def _centroid_distances(coords_pos: np.ndarray, coords_neg: np.ndarray, labels: np.ndarray) -> np.ndarray:
    """到组质心的距离：sqrt(正轴空间距离² − 负轴空间距离²)（Lingoes 校正，与 vegan 一致）。"""
    n = len(labels)
    d_pos = np.zeros(n)
    d_neg = np.zeros(n)
    for g in np.unique(labels):
        idx = labels == g
        if coords_pos.shape[1]:
            c = coords_pos[idx].mean(axis=0)
            d_pos[idx] = ((coords_pos[idx] - c) ** 2).sum(axis=1)
        if coords_neg.shape[1]:
            c = coords_neg[idx].mean(axis=0)
            d_neg[idx] = ((coords_neg[idx] - c) ** 2).sum(axis=1)
    return np.sqrt(np.clip(d_pos - d_neg, 0.0, None))


def permdisp(dist: np.ndarray, labels: list[str] | np.ndarray,
             permutations: int = PERMUTATIONS_DEFAULT, seed: int = SEED_DEFAULT,
             alpha: float = 0.05) -> dict:
    labels = np.asarray(labels)
    coords_pos, coords_neg = _pcoa_decompose(dist)
    d_obs = _centroid_distances(coords_pos, coords_neg, labels)
    f_obs = _permdisp_f(d_obs, labels)
    rng = np.random.default_rng(seed + 1)
    ge = 0
    for _ in range(int(permutations)):
        f_perm = _permdisp_f(d_obs, rng.permutation(labels))
        if f_perm >= f_obs - 1e-12:
            ge += 1
    p = (1.0 + ge) / (int(permutations) + 1.0)
    return {
        "pseudo_f": _r(f_obs), "p_value": _r(p, 6), "permutations": int(permutations),
        "seed": int(seed) + 1, "alpha": float(alpha), "significant": bool(p < alpha),
        "mean_distance_to_centroid": {
            str(g): _r(float(d_obs[labels == g].mean())) for g in np.unique(labels)
        },
    }


# --------------------------------------------------------------------------- 3.4 警示


_CONTROL_KEYS = ("neg", "negative", "blank", "阴性", "空白", "nc", "blank control",
                 "negative_control", "control_blank", "blank_control")


def _is_control_value(value) -> bool:
    v = str(value).strip().lower()
    if v in ("", "nan", "none"):
        return False
    if v in ("true", "1", "yes", "y", "是"):
        return True
    return any(k == v or k in v for k in _CONTROL_KEYS)


def _negative_control_mask(meta: pd.DataFrame) -> np.ndarray:
    mask = np.zeros(len(meta), dtype=bool)
    for col in ("is_negative_control", "control_type", "sample_type", "group"):
        if col in meta.columns:
            mask |= np.array([_is_control_value(v) for v in meta[col]], dtype=bool)
    return mask


def assess_warnings(raw_counts: pd.DataFrame, meta: pd.DataFrame) -> dict:
    """低生物量与污染提示（规则与文案见 docs/AMPLICON_RULES.md 第 4 节）。"""
    meta = meta.loc[[s for s in meta.index if s in raw_counts.columns]]
    counts = raw_counts[meta.index]
    ctrl_mask = _negative_control_mask(meta)
    warnings: list[dict] = []
    if not ctrl_mask.any():
        warnings.append({"code": "W_NO_NEGATIVE_CONTROL", "severity": "warning",
                         "message": WARNING_TEXTS["W_NO_NEGATIVE_CONTROL"]})
    totals = counts.sum(axis=0)
    low = [str(s) for s in totals.index[totals < LOW_BIOMASS_READS]]
    if low:
        warnings.append({
            "code": "W_LOW_BIOMASS", "severity": "warning",
            "message": WARNING_TEXTS["W_LOW_BIOMASS"].format(samples="、".join(low)),
            "samples": low,
        })
    suspected: list[str] = []
    if ctrl_mask.any():
        bio_mask = ~ctrl_mask
        rel = counts.div(counts.sum(axis=0).replace(0, np.nan), axis=1).fillna(0.0)
        ctrl_mean = rel.loc[:, ctrl_mask].mean(axis=1)
        bio_mean = rel.loc[:, bio_mask].mean(axis=1) if bio_mask.any() else pd.Series(0.0, index=rel.index)
        hit = (ctrl_mean > 0.01) & (ctrl_mean >= 5.0 * bio_mean)
        suspected = [str(f) for f in rel.index[hit]]
        if suspected:
            warnings.append({
                "code": "W_CONTAMINATION_SUSPECTED", "severity": "warning",
                "message": WARNING_TEXTS["W_CONTAMINATION_SUSPECTED"].format(features="、".join(suspected)),
                "features": suspected,
            })
    return {
        "negative_control_present": bool(ctrl_mask.any()),
        "negative_control_samples": [str(s) for s in meta.index[ctrl_mask]],
        "low_biomass_samples": low,
        "contamination_suspected_features": suspected,
        "warnings": warnings,
    }


# --------------------------------------------------------------------------- 差异丰度（R）


def _read_method_table(path: Path, method: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype={"feature_id": str})
    df = df[["feature_id", "effect", "pvalue", "qvalue"]].copy()
    df["method"] = method
    return df


def run_da_methods(counts: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                   reference: str, target: str, out_dir: str | Path,
                   *, rscript: str | None = None, alpha_da: float = ALPHA_DA_DEFAULT,
                   seed: int = SEED_DEFAULT, timeout: int = 3600) -> dict:
    """调用 Rscript 跑四个差异丰度方法并合并成共识表。"""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sub_meta = meta.loc[meta[group_col].isin([reference, target])]
    sizes = sub_meta[group_col].value_counts()
    if sizes.get(reference, 0) < 2 or sizes.get(target, 0) < 2:
        raise AmpliconError(
            f"差异丰度要求 reference={reference!r} 与 target={target!r} 各至少 2 个样本"
            f"（实际 {reference}={int(sizes.get(reference, 0))}, {target}={int(sizes.get(target, 0))}）",
            code="E_AMPLICON_GROUP",
        )
    samples = [s for s in sub_meta.index if s in counts.columns]
    if len(samples) < len(sub_meta):
        missing = [s for s in sub_meta.index if s not in counts.columns]
        raise AmpliconError(f"样本表中的样本不在计数表里：{missing[:5]}", code="E_AMPLICON_SAMPLES")
    table_path = out_dir / "da_input_table.tsv"
    obs_path = out_dir / "da_input_obs.tsv"
    table = counts[samples].copy()
    table.insert(0, "feature_id", table.index)
    table.to_csv(table_path, sep="\t", index=False)
    pd.DataFrame({"sample": samples, "group": sub_meta.loc[samples, group_col].astype(str).to_numpy()}).to_csv(
        obs_path, sep="\t", index=False)

    script = Path(__file__).resolve().parent.parent / "scripts" / "amplicon" / "run_da_methods.R"
    if not script.exists():
        raise AmpliconError(f"缺少 R 脚本：{script}", code="E_DA_SCRIPT_MISSING")
    cmd = [_resolve_rscript(rscript), str(script), "--table", str(table_path),
           "--observations", str(obs_path), "--group-column", "group",
           "--reference", str(reference), "--target", str(target), "--out", str(out_dir),
           "--seed", str(seed), "--alpha", str(alpha_da)]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    (out_dir / "rscript.log").write_text(
        (proc.stdout or "") + ("\n[stderr]\n" + proc.stderr if proc.stderr else ""), encoding="utf-8")
    statuses: dict[str, dict] = {}
    tables: dict[str, pd.DataFrame] = {}
    for method in DA_METHODS:
        tsv = out_dir / f"{method}.tsv"
        err = out_dir / f"{method}.error.txt"
        if tsv.exists():
            tables[method] = _read_method_table(tsv, method)
            statuses[method] = {"status": "ok"}
        else:
            detail = err.read_text(encoding="utf-8").strip()[:500] if err.exists() else (
                f"Rscript 退出码 {proc.returncode}：" + ((proc.stderr or "").strip()[-300:]))
            statuses[method] = {"status": "failed", "error": detail}
    if not tables:
        raise AmpliconError("四个差异丰度方法全部失败，详见 da/rscript.log",
                            code="E_DA_RUN", hint=f"查看 {out_dir / 'rscript.log'}")

    # 合并：所有过滤后 feature 为行；缺值保持 NA
    features = list(counts.index)
    out = pd.DataFrame(index=pd.Index(features, name="feature_id"))
    for method in DA_METHODS:
        if method in tables:
            t = tables[method].set_index("feature_id")
            out[f"{method}_effect"] = t["effect"].reindex(features)
            out[f"{method}_q"] = t["qvalue"].reindex(features)
        else:
            out[f"{method}_effect"] = np.nan
            out[f"{method}_q"] = np.nan

    called_lists, directions, n_called_list, consistent_list = [], [], [], []
    for feat in features:
        called, signs, methods_called = [], [], []
        for method in DA_METHODS:
            q = out.at[feat, f"{method}_q"]
            eff = out.at[feat, f"{method}_effect"]
            if pd.notna(q) and pd.notna(eff) and float(q) < alpha_da and float(eff) != 0:
                called.append(method)
                signs.append(1 if float(eff) > 0 else -1)
                methods_called.append(method)
        n = len(called)
        consistent = bool(n == 0 or len(set(signs)) == 1)
        consensus = bool(n >= 2 and consistent)
        direction = "+" if signs and signs[0] > 0 else ("-" if signs else "")
        called_lists.append(";".join(methods_called))
        directions.append(direction)
        n_called_list.append(n)
        consistent_list.append(consistent)
    out["methods_significant"] = called_lists
    out["n_methods_significant"] = n_called_list
    out["direction_consistent"] = consistent_list
    out["consensus_significant"] = [bool(n >= 2 and c) for n, c in zip(n_called_list, consistent_list)]
    out["direction"] = directions
    out = out.reset_index()
    out.to_csv(out_dir / "consensus.tsv", sep="\t", index=False)
    warnings = []
    if len(tables) < 2:
        warnings.append({"code": "W_DA_METHODS_FEW", "severity": "warning",
                         "message": WARNING_TEXTS["W_DA_METHODS_FEW"].format(
                             methods="、".join(tables.keys()) or "无"),
                         "methods_ok": [m for m in DA_METHODS if statuses[m]["status"] == "ok"]})
    return {
        "alpha_da": float(alpha_da),
        "reference": reference, "target": target,
        "methods": statuses,
        "n_consensus_significant": int(out["consensus_significant"].sum()),
        "warnings": warnings,
        "consensus": out,
    }


# --------------------------------------------------------------------------- 总入口


def run_amplicon(table_path: str | Path, observations_path: str | Path, out_dir: str | Path,
                 *, group_column: str | None = None, reference: str | None = None,
                 target: str | None = None, permutations: int = PERMUTATIONS_DEFAULT,
                 seed: int = SEED_DEFAULT, alpha: float = 0.05,
                 alpha_da: float = ALPHA_DA_DEFAULT, rscript: str | None = None,
                 skip_da: bool = False, timeout: int = 3600) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_counts, taxonomy = load_counts(table_path)
    meta = load_observations(observations_path, group_column)
    group_col = meta.attrs["group_column"]
    obs_in_counts = [s for s in meta.index if s in raw_counts.columns]
    if not obs_in_counts:
        raise AmpliconError("样本表里的样本都不在计数表中", code="E_AMPLICON_SAMPLES")
    missing_in_table = [s for s in meta.index if s not in raw_counts.columns]
    if missing_in_table:
        raise AmpliconError(f"样本表中的样本不在计数表里：{missing_in_table[:5]}", code="E_AMPLICON_SAMPLES")
    counts_all = raw_counts[list(meta.index)]

    filtered = filter_features(counts_all)
    if filtered.shape[0] == 0:
        raise AmpliconError("过滤后没有 feature（总计数 ≥ 10 且在 ≥ 10% 样本检出）",
                            code="E_AMPLICON_EMPTY")

    # 分组与 reference/target
    levels = list(dict.fromkeys(meta[group_col].dropna().astype(str)))
    if reference is None or target is None:
        if len(levels) == 2 and reference is None and target is None:
            reference, target = levels[0], levels[1]
        elif len(levels) == 2 and reference in levels and target is None:
            target = levels[0] if levels[1] == reference else levels[1]
        elif len(levels) == 2 and target in levels and reference is None:
            reference = levels[0] if levels[1] == target else levels[1]
    if reference is not None and target is not None:
        if reference == target or reference not in levels or target not in levels:
            raise AmpliconError(f"reference/target 不在分组取值中：reference={reference!r}, target={target!r}，可选 {levels}",
                                code="E_AMPLICON_GROUP")
        pair_meta = meta.loc[meta[group_col].astype(str).isin([reference, target])]
    elif len(levels) > 2:
        pair_meta = meta
    else:
        raise AmpliconError(f"无法确定 reference/target（分组取值：{levels}）；请用 --reference/--target 指定",
                            code="E_AMPLICON_GROUP")

    pair_counts = filtered[list(pair_meta.index)]
    alpha_df = alpha_diversity(pair_counts)
    alpha_group = {}
    for g in dict.fromkeys(pair_meta[group_col].astype(str)):
        samples = [s for s in pair_meta.index if str(pair_meta.at[s, group_col]) == g]
        sub = alpha_df.loc[[s for s in samples if s in alpha_df.index]]
        alpha_group[g] = {
            "n_samples": int(len(sub)),
            "observed_mean": _r(sub["observed"].mean(), 2), "observed_sd": _r(sub["observed"].std(ddof=1), 2) if len(sub) > 1 else None,
            "shannon_mean": _r(sub["shannon"].mean()), "shannon_sd": _r(sub["shannon"].std(ddof=1)) if len(sub) > 1 else None,
            "simpson_mean": _r(sub["simpson"].mean()), "simpson_sd": _r(sub["simpson"].std(ddof=1)) if len(sub) > 1 else None,
        }

    dists = beta_distances(pair_counts)
    labels = pair_meta[group_col].astype(str).to_numpy()
    beta_results = {}
    rows = []
    for metric in ("bray_curtis", "jaccard", "aitchison"):
        pm = permanova(dists[metric], labels, permutations, seed, alpha)
        pd_res = permdisp(dists[metric], labels, permutations, seed, alpha)
        beta_results[metric] = {"permanova": pm, "permdist": pd_res}
        rows.append({
            "distance": metric,
            "permanova_pseudo_f": pm["pseudo_f"], "permanova_r2": pm["r2"], "permanova_p": pm["p_value"],
            "permanova_significant": pm["significant"],
            "permdisp_pseudo_f": pd_res["pseudo_f"], "permdisp_p": pd_res["p_value"],
            "permdisp_significant": pd_res["significant"],
        })
    pd.DataFrame(rows).to_csv(out_dir / "permanova.tsv", sep="\t", index=False)

    warn_info = assess_warnings(raw_counts, meta)
    warnings = list(warn_info["warnings"])

    da_summary: dict
    if skip_da:
        da_summary = {"status": "skipped", "alpha_da": float(alpha_da),
                      "methods": {m: {"status": "skipped"} for m in DA_METHODS},
                      "n_consensus_significant": None}
    else:
        if reference is None or target is None:
            raise AmpliconError("多组数据做差异丰度需要 --reference 与 --target", code="E_AMPLICON_GROUP")
        da = run_da_methods(pair_counts, meta, group_col, reference, target, out_dir / "da",
                            rscript=rscript, alpha_da=alpha_da, seed=seed, timeout=timeout)
        warnings.extend(da["warnings"])
        cons = da["consensus"]
        if taxonomy:
            cons.insert(1, "taxonomy", cons["feature_id"].map(taxonomy).fillna(""))
        cons.to_csv(out_dir / "differential_consensus.tsv", sep="\t", index=False)
        da_summary = {"status": "ok", "alpha_da": float(alpha_da),
                      "reference": reference, "target": target,
                      "methods": da["methods"],
                      "n_consensus_significant": da["n_consensus_significant"],
                      "n_features": int(len(cons))}

    alpha_df.reset_index().to_csv(out_dir / "alpha_diversity.tsv", sep="\t", index=False)
    result = {
        "schema": "omicsflow-amplicon-1",
        "params": {
            "group_column": group_col, "reference": reference, "target": target,
            "permutations": int(permutations), "seed": int(seed), "alpha": float(alpha),
            "alpha_da": float(alpha_da),
            "filter_min_total": FILTER_MIN_TOTAL, "filter_min_prevalence": FILTER_MIN_PREVALENCE,
            "low_biomass_reads": LOW_BIOMASS_READS,
        },
        "input": {"n_samples": int(raw_counts.shape[1]),
                  "n_features_raw": int(raw_counts.shape[0]),
                  "n_features_filtered": int(filtered.shape[0]),
                  "samples_analysed": int(pair_counts.shape[1]),
                  "groups": {str(g): int((labels == g).sum()) for g in dict.fromkeys(labels)}},
        "alpha_diversity": {"by_group": alpha_group},
        "beta_diversity": beta_results,
        "da": da_summary,
        "warnings": warnings,
        "negative_control": {
            "present": warn_info["negative_control_present"],
            "samples": warn_info["negative_control_samples"],
            "low_biomass_samples": warn_info["low_biomass_samples"],
            "contamination_suspected_features": warn_info["contamination_suspected_features"],
        },
        "rules": "docs/AMPLICON_RULES.md",
    }
    (out_dir / "amplicon.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    report = format_amplicon_report(result)
    (out_dir / "amplicon_report.md").write_text(report, encoding="utf-8")
    result["_out_dir"] = str(out_dir)
    return result


def format_amplicon_report(result: dict) -> str:
    p = result["params"]
    lines = ["# 16S 扩增子分析报告", ""]
    warns = result.get("warnings", [])
    if warns:
        lines.append("## ⚠ 警示（先读）")
        lines.append("")
        for w in warns:
            lines.append(f"- **{w['code']}**：{w['message']}")
        lines.append("")
    lines.append("## 1. 输入与过滤")
    lines.append("")
    inp = result["input"]
    lines.append(f"- 样本数：{inp['n_samples']}（进入分析 {inp['samples_analysed']}）；"
                 f"分组：{inp.get('groups')}")
    lines.append(f"- feature：原始 {inp['n_features_raw']} → 过滤后 {inp['n_features_filtered']}"
                 f"（保留总计数 ≥ {p['filter_min_total']} 且在 ≥ {p['filter_min_prevalence']:.0%} 样本检出）")
    lines.append(f"- reference = {p['reference']}，target = {p['target']}；PERMANOVA 置换 {p['permutations']} 次，seed {p['seed']}")
    lines.append("")
    lines.append("## 2. α 多样性（过滤后计数）")
    lines.append("")
    lines.append("| 分组 | n | Observed 均值 | Shannon 均值 | Simpson 均值 |")
    lines.append("|---|---|---|---|---|")
    for g, v in result["alpha_diversity"]["by_group"].items():
        lines.append(f"| {g} | {v['n_samples']} | {v['observed_mean']} | {v['shannon_mean']} | {v['simpson_mean']} |")
    lines.append("")
    lines.append("## 3. β 多样性、PERMANOVA 与 PERMDISP")
    lines.append("")
    lines.append("| 距离 | PERMANOVA pseudo-F | R² | p | PERMDISP F | p |")
    lines.append("|---|---|---|---|---|---|")
    for metric, v in result["beta_diversity"].items():
        pm, pdm = v["permanova"], v["permdist"]
        lines.append(f"| {metric} | {pm['pseudo_f']} | {pm['r2']} | {pm['p_value']} | {pdm['pseudo_f']} | {pdm['p_value']} |")
    lines.append("")
    lines.append(f"PERMANOVA / PERMDISP 显著阈值：p < {p['alpha']:g}（与表中判定一致；置换 {p['permutations']} 次，seed {p['seed']}）。")
    lines.append("")
    for metric, v in result["beta_diversity"].items():
        pm, pdm = v["permanova"], v["permdist"]
        if pm["significant"] and pdm["significant"]:
            lines.append(f"- **注意（{metric}）**：PERMANOVA 与 PERMDISP 均显著，组间差异可能由组内离散度不同驱动，不能直接解释为组成整体位移。")
        if metric == "jaccard" and pm["pseudo_f"] in (0, 0.0) and pm["p_value"] in (1, 1.0):
            lines.append("- **Jaccard 距离说明**：所有样本检出的类群集合完全相同（二元 Jaccard 距离全为 0），"
                         "因此 PERMANOVA F=0、p=1 是预期结果，不能解读为“两组没有差异”；"
                         "请结合丰度距离（Bray-Curtis / Aitchison）判断。")
    lines.append("")
    lines.append("## 4. 差异丰度多方法共识（q < {:.2f}；至少 2 个方法显著且方向一致）".format(p["alpha_da"]))
    lines.append("")
    da = result["da"]
    if da.get("status") == "skipped":
        lines.append("- 本次跳过了差异丰度（--skip-da）。")
    else:
        lines.append(f"- {da.get('reference')} → {da.get('target')}；共识阳性 feature 数：{da.get('n_consensus_significant')}")
        lines.append("")
        lines.append("| 方法 | 状态 |")
        lines.append("|---|---|")
        for m in DA_METHODS:
            st = da["methods"].get(m, {})
            text = "ok" if st.get("status") == "ok" else (st.get("error") or st.get("status") or "failed")
            lines.append(f"| {DA_METHOD_LABELS[m]} | {text} |")
    lines.append("")
    lines.append("## 5. 说明")
    lines.append("")
    lines.append("- 规则与阈值预登记：`docs/AMPLICON_RULES.md`；每个方法的完整结果见 `da/<method>.tsv`，合并表见 `differential_consensus.tsv`。")
    lines.append("- 差异丰度只表示相对丰度差异，不等于绝对丰度变化；没有阴性对照时不能排除环境污染（见顶部警示）。")
    if not result["negative_control"]["present"]:
        lines.append("- 本次没有阴性对照，任何“未污染”的判断都不成立。")
    lines.append("")
    return "\n".join(lines)


def format_amplicon(result: dict) -> str:
    p = result["params"]
    parts = [f"16S 扩增子分析：样本 {result['input']['n_samples']}，feature "
             f"{result['input']['n_features_raw']} → {result['input']['n_features_filtered']}（过滤后）",
             f"分组：{result['input'].get('groups')}（reference={p['reference']}, target={p['target']}）"]
    for metric, v in result["beta_diversity"].items():
        pm, pdm = v["permanova"], v["permdist"]
        parts.append(f"  {metric}: PERMANOVA F={pm['pseudo_f']} R2={pm['r2']} p={pm['p_value']} "
                     f"| PERMDISP p={pdm['p_value']}")
    if result["da"].get("status") == "ok":
        parts.append(f"  差异丰度共识阳性：{result['da']['n_consensus_significant']} 个 feature")
    else:
        parts.append("  差异丰度：未运行")
    for w in result.get("warnings", []):
        parts.append(f"  ⚠ {w['code']}: {w['message']}")
    if result.get("_out_dir"):
        parts.append(f"  输出目录：{result['_out_dir']}")
    return "\n".join(parts)


def cmd_amplicon(args) -> int:
    if getattr(args, "deliver", False):
        from .gate import build_amplicon_package
        if args.skip_da:
            raise SystemExit("--deliver 需要差异丰度结果，不能与 --skip-da 同用")
        if args.alpha_da is not None:
            raise SystemExit("--deliver 全包只用一个显著阈值，请用 --alpha，不要再给 --alpha-da")
        built = build_amplicon_package(
            args.table, args.observations, args.out, taxonomy=args.taxonomy,
            group_column=args.group_column, reference=args.reference, target=args.target,
            permutations=args.permutations, seed=args.seed, alpha=args.alpha)
        summary = (built["crosscheck"].get("verify") or {}).get("summary", {})
        print(f"[amplicon] 交付包：{built['delivery']}")
        print(f"[amplicon] 数值核对：{summary.get('verified', 0)}/{summary.get('total', 0)} 通过，"
              f"{summary.get('refuted', 0)} 项不符")
        return 0 if summary.get("total") and not summary.get("refuted") else 3
    result = run_amplicon(
        args.table, args.observations, args.out,
        group_column=getattr(args, "group_column", None),
        reference=getattr(args, "reference", None),
        target=getattr(args, "target", None),
        permutations=getattr(args, "permutations", PERMUTATIONS_DEFAULT),
        seed=getattr(args, "seed", SEED_DEFAULT),
        alpha=getattr(args, "alpha", 0.05),
        alpha_da=ALPHA_DA_DEFAULT if args.alpha_da is None else args.alpha_da,
        rscript=getattr(args, "rscript", None),
        skip_da=bool(getattr(args, "skip_da", False)),
    )
    print(format_amplicon(result))
    return 0