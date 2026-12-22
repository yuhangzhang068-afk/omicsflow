"""Metabolomics downstream analysis (OP 4.1–4.3): QC, missing values, normalization,
linear/ratio model families with within-family FDR, leak-free PLS-DA CV, pathways, plots.

Pre-registered rules & thresholds: ``docs/METABOLOMICS_RULES.md``.
"""

from __future__ import annotations

import csv

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import hypergeom, spearmanr
from sklearn.cross_decomposition import PLSRegression
from sklearn.feature_selection import f_classif
from sklearn.metrics import balanced_accuracy_score, confusion_matrix
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

from .errors import OmicsFlowError, Severity

MAX_MISSING_DEFAULT = 0.5
HIGH_QC_CV_PCT = 30.0
DRIFT_RHO_THRESHOLD = 0.50
DRIFT_P_THRESHOLD = 0.05
ALPHA_DEFAULT = 0.05
DEFAULT_SEED = 123


class MetabolomicsError(OmicsFlowError, RuntimeError):
    code = "E_METABOLOMICS"
    severity = Severity.NEEDS_HUMAN
    hint = "检查定量表、样本表与 ratios/pathways 文件（规则见 docs/METABOLOMICS_RULES.md）"


def _r(x, digits: int = 4):
    if x is None:
        return None
    try:
        xf = float(x)
    except (TypeError, ValueError):
        return None
    if np.isnan(xf) or np.isinf(xf):
        return None
    return round(xf, digits)


def benjamini_hochberg(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini–Hochberg FDR (S4 borrow: SciPy ``false_discovery_control``, BH).

    Kept as a thin adapter so callers keep their NaN-preserving contract and the
    results stay bit-compatible with the previous implementation.
    """
    p = np.asarray(pvalues, dtype=float)
    q = np.full_like(p, np.nan, dtype=float)
    valid = ~np.isnan(p)
    if valid.any():
        q[valid] = stats.false_discovery_control(p[valid], method="bh")
    return q


# --------------------------------------------------------------------------- 4.1 输入与预处理


def _reject_duplicate_columns(path: Path, sep: str) -> None:
    try:
        with open(path, encoding="utf-8", newline="") as handle:
            header = next(csv.reader(handle, delimiter=sep), [])
    except (UnicodeDecodeError, OSError) as exc:
        raise MetabolomicsError(f"{path.name} 读取失败：{exc}", code="E_META_TABLE") from exc
    seen: set[str] = set()
    duplicated: list[str] = []
    for name in header:
        if name in seen and name not in duplicated:
            duplicated.append(name)
        seen.add(name)
    if duplicated:
        raise MetabolomicsError(f"{path.name} 列名重复：{', '.join(duplicated)}", code="E_META_TABLE")


def load_metabolites(path: str | Path) -> pd.DataFrame:
    """定量表：首列 feature_id，其余为样本；0/NA/空 均按缺失（NaN）处理。"""
    path = Path(path)
    if not path.exists():
        raise MetabolomicsError(f"定量表不存在：{path}", code="E_FILE_MISSING")
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    try:
        df = pd.read_csv(path, sep=sep)
    except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, ValueError, OSError) as exc:
        raise MetabolomicsError(f"定量表读取失败（空文件/格式损坏/编码错误）：{exc}", code="E_META_TABLE") from exc
    _reject_duplicate_columns(path, sep)
    if df.shape[1] < 2:
        raise MetabolomicsError("定量表至少要有 feature_id 列和 1 个样本列", code="E_META_TABLE")
    if df.shape[0] == 0:
        raise MetabolomicsError("定量表没有 feature 行", code="E_META_TABLE")
    first = df.columns[0]
    if first != "feature_id":
        df = df.rename(columns={first: "feature_id"})
    df["feature_id"] = df["feature_id"].astype(str)
    if df["feature_id"].duplicated().any():
        raise MetabolomicsError("feature_id 有重复", code="E_META_TABLE")
    meta_cols = [c for c in ("mz", "rt", "pathway") if c in df.columns]
    if meta_cols:
        df = df.drop(columns=meta_cols)
    try:
        mat = df.set_index("feature_id").apply(pd.to_numeric, errors="raise").astype(float)
    except Exception as exc:  # noqa: BLE001
        raise MetabolomicsError(f"定量表含非数值单元格：{exc}", code="E_META_TABLE") from exc
    arr = mat.to_numpy(dtype=float)
    if np.isinf(arr).any():
        raise MetabolomicsError("定量表含无穷值", code="E_META_TABLE")
    if (arr < 0).any():
        raise MetabolomicsError("定量表含负值", code="E_META_TABLE")
    mat = mat.where(mat > 0, np.nan)  # 0 视为缺失（NaN 也保留为缺失）
    if mat.notna().sum().sum() == 0:
        raise MetabolomicsError("定量表没有有效数值", code="E_META_TABLE")
    return mat


def load_observations(path: str | Path, group_column: str | None = None) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        raise MetabolomicsError(f"样本表不存在：{path}", code="E_FILE_MISSING")
    sep = "," if path.suffix.lower() == ".csv" else "\t"
    try:
        meta = pd.read_csv(path, sep=sep, dtype=str)
    except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, ValueError, OSError) as exc:
        raise MetabolomicsError(f"样本表读取失败（空文件/格式损坏/编码错误）：{exc}", code="E_META_OBS") from exc
    _reject_duplicate_columns(path, sep)
    if meta.shape[1] < 2:
        raise MetabolomicsError("样本表至少要有 sample 与 group 两列", code="E_META_OBS")
    if meta.shape[0] == 0:
        raise MetabolomicsError("样本表没有样本行", code="E_META_OBS")
    sample_col = "sample" if "sample" in meta.columns else meta.columns[0]
    if group_column is None:
        group_column = "group" if "group" in meta.columns else meta.columns[1]
    if group_column not in meta.columns:
        raise MetabolomicsError(f"样本表缺少分组列：{group_column}", code="E_META_OBS")
    if meta[sample_col].isna().any() or meta[group_column].isna().any():
        raise MetabolomicsError("样本表 sample 或分组列有空值", code="E_META_OBS")
    meta = meta.rename(columns={sample_col: "sample"})
    meta["sample"] = meta["sample"].astype(str)
    if meta["sample"].duplicated().any():
        raise MetabolomicsError("样本表 sample 列有重复", code="E_META_OBS")
    meta = meta.set_index("sample")
    meta.attrs["group_column"] = group_column
    return meta


def filter_missing(raw: pd.DataFrame, max_missing: float = MAX_MISSING_DEFAULT) -> tuple[pd.DataFrame, list[str]]:
    frac = raw.isna().mean(axis=1)
    dropped = [str(i) for i in raw.index[frac > max_missing]]
    kept = raw.loc[frac <= max_missing]
    if kept.shape[0] == 0:
        raise MetabolomicsError("过滤后没有 feature（缺失比例 > 阈值）", code="E_META_EMPTY")
    return kept, dropped


def impute_matrix(raw: pd.DataFrame, method: str = "knn", k: int = 5) -> tuple[pd.DataFrame, dict]:
    """在 log2 尺度插补缺失值；返回（还原原始尺度后的矩阵, 统计信息）。"""
    if method not in ("knn", "median"):
        raise MetabolomicsError(f"未知插补方法：{method}", code="E_META_PARAM")
    logx = np.log2(raw)
    values = logx.to_numpy(dtype=float).copy()
    n_feat, n_samples = values.shape
    missing = np.isnan(values)
    n_missing_total = int(missing.sum())
    imputed_per_feature = missing.sum(axis=1).astype(int)
    if method == "knn":
        for i in range(n_feat):
            obs_feat = ~np.isnan(values[i])
            if obs_feat.all():
                continue
            median_i = float(np.nanmedian(values[i])) if obs_feat.any() else 0.0
            for j in np.where(missing[i])[0]:
                # 候选邻居：该 feature 观测到、且与样本 j 有共同观测的其他样本
                dists = []
                for s in range(n_samples):
                    if s == j or np.isnan(values[i, s]):
                        continue
                    both = (~np.isnan(values[:, j])) & (~np.isnan(values[:, s]))
                    both[i] = False
                    if both.sum() < 1:
                        continue
                    d = float(np.sqrt(np.mean((values[both, j] - values[both, s]) ** 2)))
                    dists.append((d, s))
                if len(dists) < 2:
                    values[i, j] = median_i
                    continue
                dists.sort(key=lambda t: t[0])
                neigh = dists[: max(1, min(k, len(dists)))]
                w = np.array([1.0 / (d + 1e-6) for d, _ in neigh])
                vals = np.array([values[i, s] for _, s in neigh])
                values[i, j] = float(np.sum(w * vals) / np.sum(w))
    else:  # median
        for i in range(n_feat):
            row = values[i]
            if np.isnan(row).any():
                med = float(np.nanmedian(row)) if (~np.isnan(row)).any() else 0.0
                row[np.isnan(row)] = med
    imputed = pd.DataFrame(np.power(2.0, values), index=raw.index, columns=raw.columns)
    info = {
        "method": method, "k": int(k) if method == "knn" else None,
        "n_missing_cells": n_missing_total,
        "n_imputed_cells": n_missing_total,
        "n_features_with_missing": int((imputed_per_feature > 0).sum()),
        "imputed_per_feature": {str(raw.index[i]): int(imputed_per_feature[i]) for i in range(n_feat) if imputed_per_feature[i] > 0},
    }
    return imputed, info


def _qc_mask(meta: pd.DataFrame, group_col: str) -> np.ndarray:
    mask = np.zeros(len(meta), dtype=bool)
    for col in ("sample_type", "type", "is_qc"):
        if col in meta.columns:
            vals = meta[col].astype(str).str.strip().str.lower()
            mask |= vals.isin(["qc", "quality control", "quality_control", "质控", "质控样本", "true", "1", "yes", "是"]).to_numpy()
    # group 列里明确写 QC 的也算（同时会在生物学分析里被排除）
    g = meta[group_col].astype(str).str.strip().str.lower()
    mask |= g.isin(["qc", "quality control", "quality_control", "质控", "质控样本"]).to_numpy()
    return mask


def qc_metrics(raw: pd.DataFrame, meta: pd.DataFrame, group_col: str,
               injection_col: str | None = None) -> tuple[pd.DataFrame, dict]:
    """QC 样本 CV、全样本 CV、进样顺序漂移（Spearman / 斜率 / 变化%）。"""
    meta = meta.loc[[s for s in meta.index if s in raw.columns]]
    counts = raw[list(meta.index)]
    qc_mask = _qc_mask(meta, group_col)
    bio_mask = ~qc_mask
    qc_samples = list(meta.index[qc_mask])
    rows = []
    drift_used = []
    order_available = injection_col is not None and injection_col in meta.columns
    order_vals = None
    if order_available:
        try:
            order_vals = pd.to_numeric(meta[injection_col], errors="coerce")
        except Exception:  # noqa: BLE001
            order_vals = None
    if order_vals is not None and order_vals.notna().sum() >= 3:
        drift_samples = qc_samples if len(qc_samples) >= 3 else list(meta.index[bio_mask])
    else:
        drift_samples = []
    for feat in counts.index:
        x_qc = counts.loc[feat, qc_samples] if len(qc_samples) >= 2 else pd.Series(dtype=float)
        qc_cv = float(x_qc.std(ddof=1) / x_qc.mean() * 100.0) if len(x_qc) >= 2 and x_qc.mean() > 0 else np.nan
        x_bio = counts.loc[feat, list(meta.index[bio_mask])] if bio_mask.any() else pd.Series(dtype=float)
        cv_all = float(x_bio.std(ddof=1) / x_bio.mean() * 100.0) if len(x_bio) >= 2 and x_bio.mean() > 0 else np.nan
        rho = p_drift = slope = drift_pct = np.nan
        if len(drift_samples) >= 3:
            x = counts.loc[feat, drift_samples]
            order_s = order_vals.loc[drift_samples]
            valid = x.notna() & order_s.notna() & (x > 0)
            if valid.sum() >= 3:
                lx = np.log2(x[valid].to_numpy(dtype=float))
                oo = order_s[valid].to_numpy(dtype=float)
                if np.std(oo) > 0 and np.std(lx) > 0:
                    sp = spearmanr(oo, lx)
                    rho = float(sp.statistic)
                    p_drift = float(sp.pvalue)
                    slope = float(np.polyfit(oo, lx, 1)[0])
                    rng = float(oo.max() - oo.min())
                    drift_pct = float((2.0 ** (slope * rng) - 1.0) * 100.0)
        rows.append({
            "feature_id": feat,
            "missing_frac_raw": _r(raw.loc[feat].isna().mean()),
            "qc_cv_pct": _r(qc_cv), "cv_all_pct": _r(cv_all),
            "high_qc_cv": bool(pd.notna(qc_cv) and qc_cv > HIGH_QC_CV_PCT),
            "drift_spearman": _r(rho), "drift_p": _r(p_drift, 6),
            "drift_slope_log2_per_order": _r(slope, 6), "drift_pct": _r(drift_pct, 2),
            "drift_flag": bool(pd.notna(rho) and abs(rho) >= DRIFT_RHO_THRESHOLD
                               and pd.notna(p_drift) and p_drift < DRIFT_P_THRESHOLD),
        })
    df = pd.DataFrame(rows).set_index("feature_id")
    summary = {
        "n_qc_samples": int(len(qc_samples)),
        "n_bio_samples": int(bio_mask.sum()),
        "qc_cv_median_pct": _r(df["qc_cv_pct"].median()) if pd.notna(df["qc_cv_pct"]).any() else None,
        "n_high_qc_cv_features": int(df["high_qc_cv"].sum()),
        "injection_order_used": bool(len(drift_samples) >= 3),
        "drift_samples": drift_samples,
        "n_drift_features": int(df["drift_flag"].sum()),
    }
    return df, summary


def normalize_and_transform(imputed: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                            normalize: str = "pqn", transform: str = "log2") -> tuple[pd.DataFrame, dict]:
    """PQN 归一化 + log2 变换；返回 log2 尺度矩阵（feature × sample）。"""
    meta = meta.loc[[s for s in meta.index if s in imputed.columns]]
    samples = list(meta.index)
    x = imputed[samples].astype(float).copy()
    qc_mask = _qc_mask(meta, group_col)
    factors = {s: 1.0 for s in samples}
    if normalize == "pqn":
        ref_samples = list(meta.index[qc_mask]) if qc_mask.sum() >= 3 else samples
        ref = x[ref_samples].median(axis=1)
        ref = ref.loc[ref > 0]
        if ref.shape[0] == 0:
            raise MetabolomicsError("PQN 参考谱为空", code="E_META_EMPTY")
        for s in samples:
            ratio = x.loc[ref.index, s] / ref
            q = float(ratio.median())
            if q <= 0 or not np.isfinite(q):
                q = 1.0
            factors[s] = q
            x[s] = x[s] / q
    elif normalize != "none":
        raise MetabolomicsError(f"未知归一化方法：{normalize}", code="E_META_PARAM")
    if transform == "log2":
        for feat in x.index:
            mn = x.loc[feat][x.loc[feat] > 0].min()
            floor = mn / 2.0 if np.isfinite(mn) and mn > 0 else 1e-6
            x.loc[feat] = np.log2(x.loc[feat].clip(lower=floor))
    elif transform != "none":
        raise MetabolomicsError(f"未知变换方法：{transform}", code="E_META_PARAM")
    return x, {"normalize": normalize, "transform": transform, "pqn_factors": {k: _r(v, 6) for k, v in factors.items()}}


def apply_drift_correction(processed: pd.DataFrame, meta: pd.DataFrame, injection_col: str | None,
                           group_col: str, slopes: pd.Series) -> pd.DataFrame:
    """按 QC 拟合的斜率对 log2 值做线性漂移校正：x' = x - slope*(order - median(order))。"""
    if injection_col is None or injection_col not in meta.columns:
        return processed
    order = pd.to_numeric(meta.loc[processed.columns, injection_col], errors="coerce")
    valid = order.dropna().index
    if len(valid) < 3:
        return processed
    med = float(order.loc[valid].median())
    out = processed.copy()
    for feat in out.index:
        slope = slopes.get(feat, np.nan)
        if pd.notna(slope):
            out.loc[feat, valid] = out.loc[feat, valid] - float(slope) * (order.loc[valid] - med).to_numpy()
    return out


# --------------------------------------------------------------------------- 4.2 统计


def _design_matrix(meta: pd.DataFrame, group_col: str, reference: str, target: str,
                   covariates: list[str] | None) -> tuple[np.ndarray, np.ndarray, list[str], list[str]]:
    covariates = covariates or []
    missing_cols = [c for c in covariates if c not in meta.columns]
    if missing_cols:
        raise MetabolomicsError(f"协变量列不存在：{missing_cols}", code="E_META_COVARIATE")
    rows = []
    samples = []
    for sample in meta.index:
        g = str(meta.at[sample, group_col])
        if g not in (reference, target):
            continue
        vals = []
        bad = False
        for c in covariates:
            v = meta.at[sample, c]
            if pd.isna(v) or str(v).strip() == "":
                bad = True
                break
            vals.append(v)
        if bad:
            continue
        rows.append((sample, 1.0 if g == target else 0.0, vals))
        samples.append(sample)
    if len(samples) < 4:
        raise MetabolomicsError("进入统计的样本不足（两组各至少 2 个且协变量无缺失）", code="E_META_GROUP")
    cols = [np.ones(len(rows)), np.array([r[1] for r in rows], dtype=float)]
    names = ["Intercept", "group"]
    for idx, c in enumerate(covariates):
        raw_vals = [r[2][idx] for r in rows]
        numeric = pd.to_numeric(pd.Series(raw_vals), errors="coerce")
        if numeric.notna().all():
            cols.append(numeric.to_numpy(dtype=float))
            names.append(str(c))
        else:
            levels = sorted({str(v) for v in raw_vals})
            for lv in levels[1:]:
                cols.append(np.array([1.0 if str(v) == lv else 0.0 for v in raw_vals]))
                names.append(f"{c}[{lv}]")
    X = np.column_stack(cols)
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise MetabolomicsError("设计矩阵秩不足：协变量与分组共线/完全混杂", code="E_META_DESIGN")
    return X, np.array([r[1] for r in rows]), names, samples


def _ols_test(X: np.ndarray, Y: np.ndarray, names: list[str]) -> tuple[np.ndarray, np.ndarray, int]:
    """对每个行（feature）做 OLS，返回 group 系数的 (log2FC, pvalue) 与残差自由度。"""
    n, p = X.shape
    df = n - p
    if df <= 0:
        raise MetabolomicsError("残差自由度为 0：样本数不足", code="E_META_DESIGN")
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ Y  # p × n_feat
    resid = Y - X @ beta  # n × n_feat
    sse = (resid ** 2).sum(axis=0)
    sigma2 = sse / df
    g = names.index("group")
    se = np.sqrt(np.clip(sigma2 * XtX_inv[g, g], 1e-300, None))
    tstat = beta[g, :] / se
    pval = 2.0 * stats.t.sf(np.abs(tstat), df)
    return beta[g, :], pval


def linear_models(processed: pd.DataFrame, meta: pd.DataFrame, group_col: str, reference: str, target: str,
                  covariates: list[str] | None = None, alpha: float = ALPHA_DEFAULT) -> tuple[pd.DataFrame, dict]:
    X, _, names, samples = _design_matrix(meta, group_col, reference, target, covariates)
    Y = processed[samples].to_numpy(dtype=float).T  # samples × features
    features = list(processed.index)
    lfc, pval = _ols_test(X, Y, names)
    qval = benjamini_hochberg(pval)
    df = pd.DataFrame({
        "feature_id": features, "log2FC": np.round(lfc, 6), "pvalue": pval, "qvalue": qval,
        "significant": qval < alpha,
    })
    info = {
        "family": "linear", "n_features": int(len(features)), "n_samples": int(len(samples)),
        "samples": samples, "design_columns": names, "df_residual": int(len(samples) - X.shape[1]),
        "alpha": float(alpha),
        "n_significant": int(df["significant"].sum()),
        "n_up": int(((df["significant"]) & (df["log2FC"] > 0)).sum()),
        "n_down": int(((df["significant"]) & (df["log2FC"] < 0)).sum()),
    }
    return df, info


def ratio_models(processed: pd.DataFrame, ratios: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                 reference: str, target: str, covariates: list[str] | None = None,
                 alpha: float = ALPHA_DEFAULT) -> tuple[pd.DataFrame, dict]:
    if "ratio_id" not in ratios.columns or "numerator" not in ratios.columns or "denominator" not in ratios.columns:
        raise MetabolomicsError("ratios 文件需要列：ratio_id, numerator, denominator", code="E_META_RATIOS")
    missing = sorted((set(ratios["numerator"]) | set(ratios["denominator"])) - set(processed.index))
    if missing:
        raise MetabolomicsError(f"ratios 引用了不存在的 feature：{missing[:5]}", code="E_META_RATIOS")
    if ratios["ratio_id"].duplicated().any():
        raise MetabolomicsError("ratio_id 有重复", code="E_META_RATIOS")
    X, _, names, samples = _design_matrix(meta, group_col, reference, target, covariates)
    ratio_mat = pd.DataFrame(
        [processed.loc[n].to_numpy() - processed.loc[d].to_numpy() for n, d in zip(ratios["numerator"], ratios["denominator"])],
        columns=processed.columns, index=ratios["ratio_id"].astype(str),
    )
    Y = ratio_mat[samples].to_numpy(dtype=float).T
    lfc, pval = _ols_test(X, Y, names)
    qval = benjamini_hochberg(pval)
    df = pd.DataFrame({
        "ratio_id": ratios["ratio_id"].astype(str).to_numpy(),
        "numerator": ratios["numerator"].to_numpy(),
        "denominator": ratios["denominator"].to_numpy(),
        "log2FC": np.round(lfc, 6), "pvalue": pval, "qvalue": qval,
        "significant": qval < alpha,
    })
    info = {
        "family": "ratio", "n_ratios": int(len(df)), "n_samples": int(len(samples)),
        "design_columns": names, "alpha": float(alpha),
        "n_significant": int(df["significant"].sum()),
        "n_up": int(((df["significant"]) & (df["log2FC"] > 0)).sum()),
        "n_down": int(((df["significant"]) & (df["log2FC"] < 0)).sum()),
    }
    return df, info


def _fit_pls(X_train: np.ndarray, y_train: np.ndarray, comp: int) -> PLSRegression:
    pls = PLSRegression(n_components=int(comp), scale=False)
    pls.fit(X_train, y_train.reshape(-1, 1))
    return pls


def _select_components(X_train: np.ndarray, y_train: np.ndarray, max_comp: int, seed: int) -> int:
    min_class = int(min((y_train == 0).sum(), (y_train == 1).sum()))
    n_splits = max(2, min(3, min_class))
    if min_class < 2:
        return 1
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    best_comp, best_score = 1, -1.0
    for comp in range(1, max_comp + 1):
        scores = []
        for tr, te in skf.split(X_train, y_train):
            scaler = StandardScaler().fit(X_train[tr])
            pls = _fit_pls(scaler.transform(X_train[tr]), y_train[tr], comp)
            pred = pls.predict(scaler.transform(X_train[te])).ravel()
            scores.append(balanced_accuracy_score(y_train[te], (pred >= 0.5).astype(int)))
        score = float(np.mean(scores))
        if score > best_score + 1e-12:
            best_score, best_comp = score, comp
    return best_comp


def pls_da_cv(processed: pd.DataFrame, meta: pd.DataFrame, group_col: str, reference: str, target: str,
              n_folds: int = 5, n_repeats: int = 3, max_components: int = 3,
              top_k: int | None = None, seed: int = DEFAULT_SEED) -> tuple[pd.DataFrame, dict]:
    """防泄漏的 PLS-DA 交叉验证：缩放、特征选择、成分选择都在训练折内完成。"""
    ids = [s for s in meta.index if str(meta.at[s, group_col]) in (reference, target) and s in processed.columns]
    labels = np.array([1 if str(meta.at[s, group_col]) == target else 0 for s in ids])
    if min((labels == 0).sum(), (labels == 1).sum()) < 2:
        raise MetabolomicsError("PLS-DA 要求两组各至少 2 个样本", code="E_META_GROUP")
    X_all = processed[ids].to_numpy(dtype=float).T  # samples × features
    n_splits = max(2, min(int(n_folds), int(min((labels == 0).sum(), (labels == 1).sum()))))
    fold_rows = []
    preds_all, y_all = [], []
    for rep in range(int(n_repeats)):
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed + rep)
        for fold, (tr, te) in enumerate(skf.split(X_all, labels), start=1):
            X_tr, X_te = X_all[tr], X_all[te]
            y_tr, y_te = labels[tr], labels[te]
            scaler = StandardScaler().fit(X_tr)
            X_tr_s = scaler.transform(X_tr)
            X_te_s = scaler.transform(X_te)
            if top_k is not None and 0 < int(top_k) < X_tr_s.shape[1]:
                fvals, _ = f_classif(X_tr_s, y_tr)
                fvals = np.nan_to_num(fvals, nan=-1.0)
                keep = np.argsort(fvals)[::-1][: int(top_k)]
                X_tr_s, X_te_s = X_tr_s[:, keep], X_te_s[:, keep]
            comp = _select_components(X_tr_s, y_tr, int(max_components), seed + 100 * rep + fold)
            pls = _fit_pls(X_tr_s, y_tr, comp)
            pred = pls.predict(X_te_s).ravel()
            yhat = (pred >= 0.5).astype(int)
            cm = confusion_matrix(y_te, yhat, labels=[0, 1])
            tn, fp, fn, tp = (int(cm[0, 0]), int(cm[0, 1]), int(cm[1, 0]), int(cm[1, 1]))
            sens = tp / (tp + fn) if (tp + fn) > 0 else np.nan
            spec = tn / (tn + fp) if (tn + fp) > 0 else np.nan
            fold_rows.append({
                "repeat": rep + 1, "fold": fold, "n_components": comp,
                "balanced_accuracy": _r(balanced_accuracy_score(y_te, yhat), 6),
                "sensitivity_target": _r(sens, 6), "specificity_reference": _r(spec, 6),
                "n_test": int(len(te)),
            })
            preds_all.extend(pred.tolist())
            y_all.extend(y_te.tolist())
    folds_df = pd.DataFrame(fold_rows)
    preds_arr = np.array(preds_all)
    y_arr = np.array(y_all)
    ss_res = float(((y_arr - preds_arr) ** 2).sum())
    ss_tot = float(((y_arr - y_arr.mean()) ** 2).sum())
    # in-sample（单独报告，不混入 CV 指标）
    scaler_all = StandardScaler().fit(X_all)
    X_all_s = scaler_all.transform(X_all)
    if top_k is not None and 0 < int(top_k) < X_all_s.shape[1]:
        fv, _ = f_classif(X_all_s, labels)
        keep_all = np.argsort(np.nan_to_num(fv, nan=-1.0))[::-1][: int(top_k)]
        X_all_s = X_all_s[:, keep_all]
    comp_all = _select_components(X_all_s, labels, int(max_components), seed + 999)
    pls_all = _fit_pls(X_all_s, labels, comp_all)
    insample_acc = float(balanced_accuracy_score(labels, (pls_all.predict(X_all_s).ravel() >= 0.5).astype(int)))
    metrics = {
        "reference": reference, "target": target,
        "n_samples": int(len(ids)), "n_folds": int(n_splits), "n_repeats": int(n_repeats),
        "max_components": int(max_components), "top_k": int(top_k) if top_k else None,
        "balanced_accuracy_mean": _r(folds_df["balanced_accuracy"].mean(), 6),
        "balanced_accuracy_sd": _r(folds_df["balanced_accuracy"].std(ddof=1), 6) if len(folds_df) > 1 else None,
        "sensitivity_target_mean": _r(folds_df["sensitivity_target"].mean(), 6),
        "specificity_reference_mean": _r(folds_df["specificity_reference"].mean(), 6),
        "cv_q2": _r(1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan, 6),
        "in_sample_balanced_accuracy": _r(insample_acc, 6),
        "n_components_chosen": [int(c) for c in folds_df["n_components"].tolist()],
        "leakage_guard": "scaler / top_k feature selection / inner-CV component choice all fitted on training folds only",
    }
    return folds_df, metrics


def pathway_enrichment(linear: pd.DataFrame, pathways: pd.DataFrame, alpha: float = ALPHA_DEFAULT) -> tuple[pd.DataFrame, dict]:
    need = {"feature_id", "pathway_id", "pathway_name"}
    if not need.issubset(pathways.columns):
        raise MetabolomicsError(f"pathways 文件需要列：{sorted(need)}", code="E_META_PATHWAYS")
    pathways = pathways.dropna(subset=["feature_id", "pathway_id"]).copy()
    pathways["feature_id"] = pathways["feature_id"].astype(str)
    pathways["pathway_id"] = pathways["pathway_id"].astype(str)
    pathways["pathway_name"] = pathways["pathway_name"].fillna(pathways["pathway_id"]).astype(str)
    universe = set(linear["feature_id"].astype(str))
    sig = set(linear.loc[linear["significant"], "feature_id"].astype(str))
    N = len(universe)
    n = len(sig)
    rows = []
    for (pid, pname), group in pathways.groupby(["pathway_id", "pathway_name"], sort=True):
        members = set(group["feature_id"]) & universe
        M = len(members)
        if M == 0:
            continue
        k = len(members & sig)
        pval = float(hypergeom.sf(k - 1, N, M, n)) if n > 0 else 1.0
        rows.append({
            "pathway_id": pid, "pathway_name": pname, "n_pathway_features": M,
            "n_significant_in_pathway": k, "pvalue": pval,
            "overlap_features": ";".join(sorted(members & sig)),
        })
    df = pd.DataFrame(rows)
    if len(df):
        df["qvalue"] = benjamini_hochberg(df["pvalue"].to_numpy())
        df["significant"] = df["qvalue"] < alpha
        df = df.sort_values(["qvalue", "pvalue", "pathway_id"]).reset_index(drop=True)
    else:
        df = pd.DataFrame(columns=["pathway_id", "pathway_name", "n_pathway_features", "n_significant_in_pathway",
                                   "pvalue", "qvalue", "significant", "overlap_features"])
    info = {"n_pathways": int(len(df)), "n_universe": N, "n_significant_features": n,
            "alpha": float(alpha), "n_significant_pathways": int(df["significant"].sum()) if len(df) else 0}
    return df, info


# --------------------------------------------------------------------------- 4.3 可视化


def _save_fig(fig, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.subplots_adjust(left=0.14, bottom=0.20, right=0.96, top=0.88)
    fig.savefig(path, dpi=320, facecolor="white")
    import matplotlib.pyplot as plt
    plt.close(fig)


def make_figures(processed: pd.DataFrame, meta: pd.DataFrame, group_col: str, linear: pd.DataFrame,
                 qc: pd.DataFrame, out_dir: Path, pathway: pd.DataFrame | None = None,
                 reference: str | None = None, target: str | None = None,
                 alpha: float = ALPHA_DEFAULT) -> dict:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .plots import configure_fonts
    configure_fonts()  # same font family in run1 (before any other plotting) and run2

    fig_dir = out_dir / "figures"
    data_dir = out_dir / "figures" / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    qc_ids = _qc_mask(meta, group_col)
    bio_ids = [s for s, is_qc in zip(meta.index, qc_ids) if (not is_qc) and s in processed.columns]
    files = {}

    # PCA（auto-scaled，生物学样本）
    X = processed[bio_ids].to_numpy(dtype=float).T
    if X.shape[0] >= 2 and X.shape[1] >= 1:
        Xs = StandardScaler().fit_transform(X)
        Xc = Xs - Xs.mean(axis=0)
        u, s, vt = np.linalg.svd(Xc, full_matrices=False)
        scores = u * s
        var = (s ** 2) / np.sum(s ** 2) if np.sum(s ** 2) > 0 else np.zeros_like(s)
        pca_df = pd.DataFrame({
            "sample": bio_ids, "group": [str(meta.at[s, group_col]) for s in bio_ids],
            "PC1": np.round(scores[:, 0], 6),
            "PC2": np.round(scores[:, 1], 6) if scores.shape[1] > 1 else 0.0,
        })
        pca_df.to_csv(data_dir / "pca_scores.tsv", sep="\t", index=False)
        fig, ax = plt.subplots(figsize=(5, 4))
        for g, sub in pca_df.groupby("group"):
            ax.scatter(sub["PC1"], sub["PC2"], label=g, s=30)
        ax.set_xlabel(f"PC1 ({var[0]*100:.1f}%)" if len(var) else "PC1")
        ax.set_ylabel(f"PC2 ({var[1]*100:.1f}%)" if len(var) > 1 else "PC2")
        ax.set_title("PCA (auto-scaled, biological samples)")
        ax.legend(frameon=False)
        _save_fig(fig, fig_dir / "pca.png")
        files["pca"] = {"figure": "figures/pca.png", "data": "figures/data/pca_scores.tsv",
                        "variance_explained": [_r(v * 100, 2) for v in var[:2]]}

    # 火山图
    vol = linear[["feature_id", "log2FC", "pvalue", "qvalue", "significant"]].copy()
    vol.to_csv(data_dir / "volcano_data.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    y = -np.log10(vol["pvalue"].clip(lower=1e-300))
    sig_mask = vol["significant"].astype(bool)
    up = sig_mask & (vol["log2FC"] > 0)
    down = sig_mask & (vol["log2FC"] < 0)
    ax.scatter(vol.loc[~sig_mask, "log2FC"], y[~sig_mask], s=16, c="#7f8c8d", alpha=0.65,
               linewidths=0, label=f"q >= {alpha:g} (n={int((~sig_mask).sum())})")
    ax.scatter(vol.loc[up, "log2FC"], y[up], s=24, c="#c0392b", alpha=0.9, linewidths=0,
               label=f"q < {alpha:g}, up (n={int(up.sum())})")
    ax.scatter(vol.loc[down, "log2FC"], y[down], s=24, c="#2c7fb8", alpha=0.9, linewidths=0,
               label=f"q < {alpha:g}, down (n={int(down.sum())})")
    ax.axhline(-np.log10(alpha), color="grey", lw=0.7, ls="--")
    ax.axvline(0, color="grey", lw=0.5, ls="--")
    ax.set_xlabel("log2 fold change (target / reference)")
    ax.set_ylabel("-log10(p)")
    ax.set_title(f"Linear models: q < {alpha:g} significant = {int(sig_mask.sum())} / {len(vol)}")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.25, linewidth=0.5)
    _save_fig(fig, fig_dir / "volcano.png")
    files["volcano"] = {"figure": "figures/volcano.png", "data": "figures/data/volcano_data.tsv"}

    # QC CV 条形图（按 QC CV 取前 20；没有 QC CV 则用全样本 CV）
    qcol = "qc_cv_pct" if qc["qc_cv_pct"].notna().any() else "cv_all_pct"
    qdf = qc[[qcol]].dropna().sort_values(qcol, ascending=False).head(20).reset_index()
    qdf.to_csv(data_dir / "qc_cv_top.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.barh(range(len(qdf)), qdf[qcol], color="#2c7fb8")
    ax.set_yticks(range(len(qdf)))
    ax.set_yticklabels(qdf["feature_id"], fontsize=6)
    ax.invert_yaxis()
    ax.axvline(HIGH_QC_CV_PCT, color="red", lw=0.8, ls="--")
    ax.set_xlabel(qcol)
    ax.set_title(f"Top 20 CV ({qcol})")
    _save_fig(fig, fig_dir / "qc_cv.png")
    files["qc_cv"] = {"figure": "figures/qc_cv.png", "data": "figures/data/qc_cv_top.tsv"}

    # 通路条形图
    if pathway is not None and len(pathway):
        pdf = pathway.sort_values("pvalue").head(15)[["pathway_id", "pathway_name", "n_significant_in_pathway", "pvalue", "qvalue"]]
        pdf.to_csv(data_dir / "pathway_data.tsv", sep="\t", index=False)
        fig, ax = plt.subplots(figsize=(5, max(2.5, 0.3 * len(pdf))))
        ax.barh(range(len(pdf)), -np.log10(pdf["qvalue"].clip(lower=1e-300)), color="#4daf4a")
        ax.set_yticks(range(len(pdf)))
        ax.set_yticklabels(pdf["pathway_name"], fontsize=7)
        ax.invert_yaxis()
        ax.set_xlabel("-log10(q)")
        ax.set_title("Pathway enrichment (hypergeometric, BH)")
        _save_fig(fig, fig_dir / "pathway.png")
        files["pathway"] = {"figure": "figures/pathway.png", "data": "figures/data/pathway_data.tsv"}
    return files


# --------------------------------------------------------------------------- 总入口


def run_metabolomics(table_path: str | Path, observations_path: str | Path, out_dir: str | Path,
                     *, group_column: str | None = None, reference: str | None = None,
                     target: str | None = None, covariates: list[str] | None = None,
                     ratios_path: str | Path | None = None, pathways_path: str | Path | None = None,
                     max_missing: float = MAX_MISSING_DEFAULT, impute: str = "knn",
                     normalize: str = "pqn", transform: str = "log2",
                     drift_correct: bool = False, top_k: int | None = None,
                     cv_folds: int = 5, cv_repeats: int = 3, seed: int = DEFAULT_SEED,
                     alpha: float = ALPHA_DEFAULT, make_plots: bool = True) -> dict:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    raw_all = load_metabolites(table_path)
    meta = load_observations(observations_path, group_column)
    group_col = meta.attrs["group_column"]
    if "injection_order" in meta.columns:
        inj_col = "injection_order"
    else:
        inj_col = "injection_order" if "injection_order" in meta.columns else None
    missing_samples = [s for s in meta.index if s not in raw_all.columns]
    if missing_samples:
        raise MetabolomicsError(f"样本表中的样本不在定量表里：{missing_samples[:5]}", code="E_META_SAMPLES")
    raw = raw_all[list(meta.index)]
    filtered, dropped = filter_missing(raw, max_missing)
    imputed, impute_info = impute_matrix(filtered, method=impute, k=5)

    warnings: list[dict] = []
    qc_df, qc_summary = qc_metrics(filtered, meta, group_col, inj_col)
    qc_mask = _qc_mask(meta, group_col)
    bio_meta = meta.loc[[s for s in meta.index if not qc_mask[list(meta.index).index(s)]]]
    if qc_summary["n_qc_samples"] < 2:
        warnings.append({"code": "W_NO_QC_SAMPLES", "severity": "warning",
                         "message": "没有或不足 2 个 QC 样本：无法计算 QC 样本 CV 与进样漂移，数据稳定性未评估。"})
    if not qc_summary["injection_order_used"]:
        warnings.append({"code": "W_NO_INJECTION_ORDER", "severity": "warning",
                         "message": "缺少 injection_order 或样本不足 3 个：未评估进样顺序漂移。"})
    if qc_summary["n_high_qc_cv_features"] > 0:
        warnings.append({"code": "W_HIGH_QC_CV", "severity": "warning",
                         "message": f"{qc_summary['n_high_qc_cv_features']} 个 feature 的 QC CV > {HIGH_QC_CV_PCT:.0f}%（高变异）。"})
    if qc_summary["n_drift_features"] > 0:
        warnings.append({"code": "W_DRIFT_FLAGS", "severity": "warning",
                         "message": f"{qc_summary['n_drift_features']} 个 feature 存在进样顺序漂移（|rho|≥0.5 且 p<0.05）。"})

    processed, norm_info = normalize_and_transform(imputed, meta, group_col, normalize, transform)
    if drift_correct and inj_col is not None and qc_summary["injection_order_used"]:
        processed = apply_drift_correction(processed, meta, inj_col, group_col,
                                           qc_df["drift_slope_log2_per_order"])
        norm_info["drift_corrected"] = True
    else:
        norm_info["drift_corrected"] = False

    # 分组
    levels = list(dict.fromkeys(bio_meta[group_col].astype(str)))
    if reference is None or target is None:
        if len(levels) == 2 and reference is None and target is None:
            reference, target = levels[0], levels[1]
    if reference is None or target is None or reference == target or reference not in levels or target not in levels:
        raise MetabolomicsError(f"无法确定 reference/target（可选分组：{levels}）", code="E_META_GROUP")

    linear, linear_info = linear_models(processed, bio_meta, group_col, reference, target, covariates, alpha)
    linear.to_csv(out_dir / "differential_linear.tsv", sep="\t", index=False)

    ratio_info: dict
    ratio_df = None
    if ratios_path is not None:
        ratios = pd.read_csv(ratios_path, sep="\t" if str(ratios_path).endswith(".tsv") else ",")
        ratio_df, ratio_info = ratio_models(processed, ratios, bio_meta, group_col, reference, target, covariates, alpha)
        ratio_df.to_csv(out_dir / "differential_ratio.tsv", sep="\t", index=False)
    else:
        ratio_info = {"family": "ratio", "status": "skipped",
                      "message": "未提供 --ratios；比值家族未运行"}
        warnings.append({"code": "W_NO_RATIOS", "severity": "info",
                         "message": "未提供 --ratios：比值家族未运行。"})

    folds_df, pls_info = pls_da_cv(processed, bio_meta, group_col, reference, target,
                                   n_folds=cv_folds, n_repeats=cv_repeats, max_components=3,
                                   top_k=top_k, seed=seed)
    folds_df.to_csv(out_dir / "plsda_cv.tsv", sep="\t", index=False)

    pathway_info: dict
    pathway_df = None
    if pathways_path is not None:
        pathways = pd.read_csv(pathways_path, sep="\t" if str(pathways_path).endswith(".tsv") else ",")
        pathway_df, pathway_info = pathway_enrichment(linear, pathways, alpha)
        pathway_df.to_csv(out_dir / "pathways.tsv", sep="\t", index=False)
    else:
        pathway_info = {"status": "skipped", "message": "未提供 --pathways；通路富集未运行"}
        warnings.append({"code": "W_NO_PATHWAYS", "severity": "info",
                         "message": "未提供 --pathways：通路富集未运行。"})

    qc_df.reset_index().to_csv(out_dir / "qc_metrics.tsv", sep="\t", index=False)
    proc_out = processed.copy()
    proc_out.insert(0, "feature_id", proc_out.index)
    proc_out.to_csv(out_dir / "processed_matrix.tsv", sep="\t", index=False)

    figures = {}
    if make_plots:
        figures = make_figures(processed, meta, group_col, linear, qc_df, out_dir,
                               pathway=pathway_df, reference=reference, target=target)

    result = {
        "schema": "omicsflow-metabolomics-1",
        "params": {
            "group_column": group_col, "reference": reference, "target": target,
            "covariates": list(covariates or []), "max_missing": float(max_missing),
            "impute": impute, "normalize": normalize, "transform": transform,
            "drift_correct": bool(norm_info.get("drift_corrected")), "top_k": top_k,
            "cv_folds": int(cv_folds), "cv_repeats": int(cv_repeats), "seed": int(seed),
            "alpha": float(alpha),
        },
        "input": {
            "n_samples": int(raw.shape[1]), "n_bio_samples": int(len(bio_meta)),
            "n_qc_samples": int(qc_summary["n_qc_samples"]),
            "n_features_raw": int(raw.shape[0]), "n_features_filtered": int(filtered.shape[0]),
            "dropped_features": dropped,
        },
        "preprocessing": {"impute": impute_info, "normalization": norm_info},
        "qc": qc_summary,
        "linear": linear_info,
        "ratio": ratio_info,
        "plsda": pls_info,
        "pathways": pathway_info,
        "figures": figures,
        "warnings": warnings,
        "rules": "docs/METABOLOMICS_RULES.md",
    }
    (out_dir / "metabolomics.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    (out_dir / "metabolomics_report.md").write_text(_report_md(result), encoding="utf-8")
    result["_out_dir"] = str(out_dir)
    return result


def _report_md(result: dict) -> str:
    p = result["params"]
    inp = result["input"]
    qc = result["qc"]
    lines = ["# 代谢组分析报告", ""]
    if result.get("warnings"):
        lines.append("## 警示与说明")
        lines.append("")
        for w in result["warnings"]:
            lines.append(f"- **{w['code']}**：{w['message']}")
        lines.append("")
    lines.append("## 1. 输入与预处理")
    lines.append("")
    lines.append(f"- 样本：{inp['n_samples']}（生物学 {inp['n_bio_samples']}，QC {inp['n_qc_samples']}）；"
                 f"分组 reference={p['reference']}，target={p['target']}；协变量：{p['covariates'] or '无'}")
    lines.append(f"- feature：原始 {inp['n_features_raw']} → 过滤后 {inp['n_features_filtered']}"
                 f"（缺失比例 > {p['max_missing']:.0%} 删除 {len(inp['dropped_features'])} 个）")
    imp = result["preprocessing"]["impute"]
    lines.append(f"- 缺失插补：{imp['method']}（缺失单元格 {imp['n_missing_cells']}，涉及 feature {imp['n_features_with_missing']}）")
    nu = result["preprocessing"]["normalization"]
    lines.append(f"- 归一化：{nu['normalize']}；变换：{nu['transform']}；漂移校正：{'是' if nu.get('drift_corrected') else '否'}")
    lines.append("")
    lines.append("## 2. QC：CV 与进样漂移")
    lines.append("")
    lines.append(f"- QC 样本数：{qc['n_qc_samples']}；QC CV 中位数：{qc['qc_cv_median_pct']}%"
                 f"（>30% 的 feature：{qc['n_high_qc_cv_features']} 个）")
    lines.append(f"- 进样顺序漂移评估：{qc['injection_order_used']}；漂移 flag 数：{qc['n_drift_features']}")
    lines.append("")
    lines.append("## 3. 线性模型家族（家族内 BH FDR）")
    lines.append("")
    lin = result["linear"]
    lines.append(f"- 测试 feature {lin['n_features']} 个，样本 {lin['n_samples']}；设计列：{lin['design_columns']}")
    lines.append(f"- q < {lin['alpha']} 显著：{lin['n_significant']} 个（上调 {lin['n_up']}，下调 {lin['n_down']}）；火山图按同一阈值着色并标出各组计数")
    if result["ratio"].get("status") == "skipped":
        lines.append("")
        lines.append("## 4. 比值家族")
        lines.append("- 未运行：" + result["ratio"]["message"])
    else:
        ra = result["ratio"]
        lines += ["", "## 4. 比值家族（家族内 BH FDR）", "",
                  f"- 预登记比值 {ra['n_ratios']} 个；q < {ra['alpha']} 显著 {ra['n_significant']} 个"
                  f"（上调 {ra['n_up']}，下调 {ra['n_down']}）"]
    lines += ["", "## 5. PLS-DA 交叉验证（防泄漏）", "",
              f"- 外层 {result['plsda']['n_folds']} 折 × {result['plsda']['n_repeats']} 次；"
              f"CV 平衡准确率 {result['plsda']['balanced_accuracy_mean']} ± {result['plsda']['balanced_accuracy_sd']}；"
              f"灵敏度 {result['plsda']['sensitivity_target_mean']}；特异度 {result['plsda']['specificity_reference_mean']}",
              f"- CV Q²：{result['plsda']['cv_q2']}；in-sample 平衡准确率（仅参考，不计入 CV）：{result['plsda']['in_sample_balanced_accuracy']}",
              "", "## 6. 通路富集"]
    if result["pathways"].get("status") == "skipped":
        lines.append(f"- 未运行：{result['pathways']['message']}")
    else:
        pa = result["pathways"]
        lines.append(f"- 通路 {pa['n_pathways']} 条；显著 feature {pa['n_significant_features']} 个；"
                     f"q < {pa['alpha']} 显著通路 {pa['n_significant_pathways']} 条")
    lines += ["", "## 7. 图与数值核对", ""]
    if result.get("figures"):
        lines.append("每个图对应 `figures/data/` 下的 TSV（图中数值即该表数值）：")
        for name, f in result["figures"].items():
            lines.append(f"- {name}：`{f['figure']}` ← `{f['data']}`")
    else:
        lines.append("- 未生成图。")
    lines += ["", "规则与阈值预登记：`docs/METABOLOMICS_RULES.md`。", ""]
    return "\n".join(lines)


def format_metabolomics(result: dict) -> str:
    inp, qc, lin, pls = result["input"], result["qc"], result["linear"], result["plsda"]
    parts = [f"代谢组分析：样本 {inp['n_samples']}（生物学 {inp['n_bio_samples']}，QC {inp['n_qc_samples']}），"
             f"feature {inp['n_features_raw']} → {inp['n_features_filtered']}",
             f"  QC CV 中位数 {qc['qc_cv_median_pct']}%；高变异 {qc['n_high_qc_cv_features']}；漂移 flag {qc['n_drift_features']}",
             f"  线性模型 q<{lin['alpha']} 显著 {lin['n_significant']}（上 {lin['n_up']} / 下 {lin['n_down']}）"]
    if result["ratio"].get("status") != "skipped":
        ra = result["ratio"]
        parts.append(f"  比值家族显著 {ra['n_significant']}/{ra['n_ratios']}")
    parts.append(f"  PLS-DA CV 平衡准确率 {pls['balanced_accuracy_mean']} ± {pls['balanced_accuracy_sd']}（in-sample {pls['in_sample_balanced_accuracy']}）")
    if result["pathways"].get("status") != "skipped":
        parts.append(f"  通路显著 {result['pathways']['n_significant_pathways']}/{result['pathways']['n_pathways']}")
    for w in result.get("warnings", []):
        parts.append(f"  ⚠ {w['code']}: {w['message']}")
    if result.get("_out_dir"):
        parts.append(f"  输出目录：{result['_out_dir']}")
    return "\n".join(parts)


def cmd_metabolomics(args) -> int:
    result = run_metabolomics(
        args.table, args.observations, args.out,
        group_column=getattr(args, "group_column", None),
        reference=getattr(args, "reference", None),
        target=getattr(args, "target", None),
        covariates=getattr(args, "covariate", None),
        ratios_path=getattr(args, "ratios", None),
        pathways_path=getattr(args, "pathways", None),
        max_missing=getattr(args, "max_missing", MAX_MISSING_DEFAULT),
        impute=getattr(args, "impute", "knn"),
        normalize=getattr(args, "normalize", "pqn"),
        transform=getattr(args, "transform", "log2"),
        drift_correct=bool(getattr(args, "drift_correct", False)),
        top_k=getattr(args, "top_k", None),
        cv_folds=getattr(args, "cv_folds", 5),
        cv_repeats=getattr(args, "cv_repeats", 3),
        seed=getattr(args, "seed", DEFAULT_SEED),
        alpha=getattr(args, "alpha", ALPHA_DEFAULT),
    )
    print(format_metabolomics(result))
    return 0