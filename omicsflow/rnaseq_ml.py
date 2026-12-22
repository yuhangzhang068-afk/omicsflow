"""Machine-learning biomarker discovery family for bulk RNA-seq delivery (Epic V2-B).

The module trains several classifiers (L2 logistic regression, elastic-net logistic
regression, linear/RBF SVM and random forest, all from scikit-learn) with repeated
stratified cross-validation.  Feature selection (univariate ANOVA screening) is done
strictly inside every outer training fold so that out-of-fold (OOF) predictions do not
suffer from selection leakage; for small cohorts LOOCV is used and the number of
features is capped, with an explicit small-sample / optimistic-bias warning in the
summary.  Stability selection (bootstrap elastic-net selection frequency and direction)
and full-data importances are reported separately as exploratory summaries.

All outputs are written to ``<package>/9.Advanced/ml_biomarkers/`` (PNG 300 dpi + PDF
with cleared dates, TSV tables and ``manifest.json``).  Seeds are fixed from
``ctx["seed"]`` and all in-figure text is English while captions/how-to/method are
Chinese.  An independent R reference for fixed folds/features lives in
``scripts/references/ml_ref.R``.

The entry point is :func:`run_ml_biomarkers` which accepts the shared context built by
:func:`omicsflow.rnaseq_deep.build_context` and never accesses the network.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import warnings
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import theme

FAMILY = "ml_biomarkers"
BASE_REL = Path("9.Advanced") / "ml_biomarkers"
MIN_SAMPLES = 8
MAX_FEATURES_CAP = 40
TOP_MARKERS_N = 20
BOOTSTRAP_B = 50
BOOTSTRAP_CI_B = 100
RF_TREES = 100
PDF_METADATA = {"CreationDate": None, "ModDate": None}
MODEL_KEYS = ("logistic_l2", "logistic_enet", "svm_linear", "svm_rbf", "random_forest")
MODEL_LABELS = {
    "logistic_l2": "L2 logistic",
    "logistic_enet": "Elastic-net logistic",
    "svm_linear": "SVM (linear)",
    "svm_rbf": "SVM (RBF)",
    "random_forest": "Random forest",
}


# --------------------------------------------------------------------------- generic helpers
def _jsonable(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        value = float(value)
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return value
    return value


def _safe_token(text: Any, maxlen: int = 80) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    return (token[:maxlen].rstrip("._-") if len(token) > maxlen else token) or "item"


def _rel(path: Path, package: Path) -> str:
    return Path(path).resolve().relative_to(Path(package).resolve()).as_posix()


def _sanitize_pdf(path: Path) -> None:
    try:
        data = path.read_bytes()
    except OSError:
        return
    cleaned = re.sub(rb"/(CreationDate|ModDate)\s*\([^)]*\)", b"", data)
    if cleaned != data:
        try:
            path.write_bytes(cleaned)
        except OSError:
            pass


@contextmanager
def _plate():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    with plt.rc_context():
        theme.apply_rcparams(plt)
        plt.rcParams["axes.unicode_minus"] = False
        yield plt


def _save_fig(plt, fig, base: Path) -> dict[str, Path]:
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    png = base.with_suffix(".png")
    pdf = base.with_suffix(".pdf")
    dpi = int(theme.figure_spec()["dpi"])
    fig.savefig(png, dpi=dpi, facecolor="white")
    fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
    plt.close(fig)
    _sanitize_pdf(pdf)
    return {"png": png, "pdf": pdf}


def _empty(message: str) -> dict[str, Any]:
    summary = {
        "status": "skipped",
        "headline": "机器学习标志物：已跳过",
        "detail": str(message),
        "note": str(message),
        "value": 0.0,
        "figure": "",
        "n_figures": 0,
        "n_tables": 0,
    }
    return {
        "family": FAMILY,
        "figures": [],
        "tables": [],
        "summary": summary,
        "skipped": True,
        "status": "skipped",
        "error": str(message),
    }


# --------------------------------------------------------------------------- input handling
def _expression_input(ctx: dict) -> tuple[pd.DataFrame, str]:
    for key, label in (("vst", "vst"), ("normalised", "normalised")):
        frame = ctx.get(key)
        if isinstance(frame, pd.DataFrame) and frame.size:
            data = frame.copy()
            data.index = data.index.astype(str)
            data.columns = data.columns.astype(str)
            data = data.apply(pd.to_numeric, errors="coerce")
            data = data.dropna(how="all")
            if data.empty:
                continue
            data = data.fillna(data.mean(axis=1))
            data = data.dropna(axis=0, how="any")
            return data, label
    return pd.DataFrame(), "none"


def _gene_name_map(ctx: dict, genes: list[str]) -> pd.Series:
    raw = ctx.get("gene_names")
    if isinstance(raw, pd.Series):
        series = raw.copy()
        series.index = series.index.astype(str)
        mapped = series.reindex(genes)
    elif isinstance(raw, dict):
        mapped = pd.Series(raw).reindex(genes)
    else:
        mapped = pd.Series(index=genes, dtype=object)
    mapped = mapped.astype(object)
    missing = mapped.isna() | (mapped.astype(str).str.strip().isin(["", "nan", "None", "NA"]))
    mapped[missing] = pd.Series(genes, index=genes)[missing]
    return mapped.astype(str)


def _align_series(obj: Any, samples: list[str]) -> pd.Series | None:
    if obj is None:
        return None
    if isinstance(obj, pd.Series):
        series = obj.copy()
        series.index = series.index.astype(str)
        if len(set(samples) & set(series.index)) > 0:
            return series.reindex(samples)
        if len(series) == len(samples):
            return pd.Series(series.to_numpy(), index=samples)
        return None
    if isinstance(obj, dict):
        return pd.Series(obj).reindex(samples)
    try:
        series = pd.Series(obj)
    except Exception:  # noqa: BLE001
        return None
    if len(series) == len(samples):
        series.index = samples
        return series
    return None


def _infer_group_series(ctx: dict, samples: list[str]) -> pd.Series | None:
    """Find a categorical grouping column in samplesheet / observations."""
    preferred: list[str] = []
    design = ctx.get("design")
    if isinstance(design, dict) and design.get("group_column"):
        preferred.append(str(design["group_column"]))
    for contrast in ctx.get("contrasts") or []:
        if isinstance(contrast, dict) and contrast.get("variable"):
            preferred.append(str(contrast["variable"]))
    preferred += ["group", "treatment", "condition", "phenotype", "class"]
    id_cols = {"sample", "sample_id", "sampleid", "id", "bam", "fastq_1", "fastq_2"}

    def _extract(frame: Any) -> pd.Series | None:
        if not isinstance(frame, pd.DataFrame) or frame.empty:
            return None
        data = frame.copy()
        sample_col = None
        for col in data.columns:
            if str(col).strip().lower() in {"sample", "sample_id", "sampleid"}:
                sample_col = col
                break
        if sample_col is not None:
            data[sample_col] = data[sample_col].astype(str)
            data = data.drop_duplicates(subset=[sample_col], keep="first")
            data = data.set_index(sample_col)
        else:
            data.index = data.index.astype(str)
        ordered_cols = [c for c in preferred if c in data.columns]
        ordered_cols += [c for c in data.columns if c not in ordered_cols]
        for col in ordered_cols:
            if str(col).strip().lower() in id_cols:
                continue
            series = data[col].reindex(samples)
            if series.notna().sum() < 2:
                continue
            cleaned = series.astype(str).str.strip()
            cleaned = cleaned.where(~cleaned.isin(["", "nan", "None", "NA"]))
            uniq = sorted(set(cleaned.dropna()))
            if 2 <= len(uniq) <= max(2, min(10, len(samples) // 2 + 1)):
                out = pd.Series(cleaned.to_numpy(), index=samples, name=str(col))
                if out.notna().all():
                    return out
        return None

    for frame in (ctx.get("samplesheet"), ctx.get("observations")):
        found = _extract(frame)
        if found is not None:
            return found
    return None


def _resolve_groups(ctx: dict, samples: list[str]) -> tuple[pd.Series | None, str]:
    groups = _align_series(ctx.get("groups"), samples)
    if groups is not None:
        cleaned = groups.astype(str).str.strip()
        cleaned = cleaned.where(~cleaned.isin(["", "nan", "None", "NA"]))
        uniq = sorted(set(cleaned.dropna().tolist()))
        if len(uniq) >= 2:
            name = str(groups.name) if groups.name is not None else "group"
            return pd.Series(cleaned.to_numpy(), index=samples, name=name), name
    inferred = _infer_group_series(ctx, samples)
    if inferred is not None:
        name = str(inferred.name) if inferred.name is not None else "group"
        return pd.Series(inferred.to_numpy(), index=samples, name=name), name
    return None, "group"


def _differential_log2fc(ctx: dict) -> pd.Series:
    """Map gene_id -> |log2FC| from any provided differential tables (descriptive only)."""
    out: dict[str, float] = {}
    raw = ctx.get("differential")
    if not isinstance(raw, dict):
        return pd.Series(dtype=float)
    for _, frame in raw.items():
        if not isinstance(frame, pd.DataFrame) or frame.empty:
            continue
        cols = {str(c).lower(): c for c in frame.columns}
        gene_col = cols.get("gene_id") or cols.get("gene") or cols.get("feature_id")
        lfc_col = None
        for cand in ("log2foldchange", "log2fc", "logfc", "lfc"):
            if cand in cols:
                lfc_col = cols[cand]
                break
        if gene_col is None or lfc_col is None:
            continue
        for gid, lfc in zip(frame[gene_col].astype(str), pd.to_numeric(frame[lfc_col], errors="coerce")):
            if gid not in out and pd.notna(lfc) and math.isfinite(float(lfc)):
                out[gid] = float(lfc)
    return pd.Series(out, dtype=float)


def _anova_f(X: np.ndarray, y_idx: np.ndarray, n_classes: int) -> np.ndarray:
    """Vectorised one-way ANOVA F statistic for every row of ``X`` (genes x samples)."""
    X = np.asarray(X, dtype=float)
    n = X.shape[1]
    if n <= n_classes or n_classes < 2:
        return np.zeros(X.shape[0], dtype=float)
    grand = X.mean(axis=1)
    between = np.zeros(X.shape[0], dtype=float)
    within = np.zeros(X.shape[0], dtype=float)
    for k in range(n_classes):
        mask = y_idx == k
        nk = int(mask.sum())
        if nk == 0:
            continue
        mean_k = X[:, mask].mean(axis=1)
        between += nk * (mean_k - grand) ** 2
        within += ((X[:, mask] - mean_k[:, None]) ** 2).sum(axis=1)
    df_b = n_classes - 1
    df_w = n - n_classes
    with np.errstate(divide="ignore", invalid="ignore"):
        f = (between / df_b) / (within / df_w)
    f[~np.isfinite(f)] = 0.0
    return f


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    mask = np.isfinite(p)
    vals = p[mask]
    n = len(vals)
    if n == 0:
        return out
    order = np.argsort(vals, kind="mergesort")
    ranked = vals[order] * n / np.arange(1, n + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    tmp = np.empty(n, dtype=float)
    tmp[order] = np.clip(ranked, 0.0, 1.0)
    out[mask] = tmp
    return out


# --------------------------------------------------------------------------- CV design
def _cv_spec(n_samples: int) -> tuple[int, int]:
    if n_samples <= 22:
        return n_samples, 1  # LOOCV
    if n_samples <= 45:
        return 4, 3
    return 5, 2


def _max_features(n_samples: int) -> int:
    if n_samples <= 20:
        return int(min(MAX_FEATURES_CAP, max(4, n_samples // 2)))
    return int(min(MAX_FEATURES_CAP, max(10, n_samples // 2)))


def _assign_folds(y: np.ndarray, n_folds: int, n_repeats: int, seed: int) -> list[dict[str, Any]]:
    """Deterministic stratified fold assignments (LOOCV when n_folds == n_samples)."""
    n = len(y)
    classes = sorted(set(y.tolist()))
    folds: list[dict[str, Any]] = []
    if n_folds >= n:
        for i in range(n):
            test_idx = np.array([i])
            train_idx = np.array([j for j in range(n) if j != i])
            folds.append({"repeat": 1, "fold": i + 1, "train": train_idx, "test": test_idx})
        return folds
    for repeat in range(1, n_repeats + 1):
        rng = np.random.default_rng(int(seed) + 1009 * repeat)
        fold_of = np.full(n, -1, dtype=int)
        for cls in classes:
            idx = np.flatnonzero(y == cls)
            idx = idx[rng.permutation(len(idx))]
            for pos, sample_idx in enumerate(idx):
                fold_of[sample_idx] = pos % n_folds
        for fold in range(n_folds):
            test_idx = np.flatnonzero(fold_of == fold)
            train_idx = np.flatnonzero(fold_of != fold)
            if len(test_idx) == 0 or len(train_idx) == 0:
                continue
            if len(set(y[train_idx].tolist())) < 2:
                continue
            folds.append({"repeat": repeat, "fold": fold + 1, "train": train_idx, "test": test_idx})
    return folds


def _make_model(key: str, seed: int) -> Any:
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    if key == "logistic_l2":
        est = LogisticRegression(alpha=1.0, l1_ratio=0.0, solver="lbfgs", max_iter=2000)
    elif key == "logistic_enet":
        est = LogisticRegression(alpha=1.0, l1_ratio=0.5, solver="saga", max_iter=4000,
                                 tol=1e-3, random_state=int(seed))
    elif key == "svm_linear":
        est = SVC(kernel="linear", C=1.0, probability=True, random_state=int(seed))
    elif key == "svm_rbf":
        est = SVC(kernel="rbf", C=1.0, gamma="scale", probability=True, random_state=int(seed))
    elif key == "random_forest":
        est = RandomForestClassifier(n_estimators=RF_TREES, min_samples_leaf=2,
                                     max_features="sqrt", random_state=int(seed), n_jobs=1)
    else:  # pragma: no cover - defensive
        raise ValueError(f"unknown model: {key}")
    return Pipeline([("scaler", StandardScaler()), ("model", est)])


def _proba_matrix(model: Any, X: np.ndarray, classes: list[str]) -> np.ndarray:
    """Predict probabilities aligned to the global ``classes`` order."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        proba = model.predict_proba(X)
    out = np.zeros((X.shape[0], len(classes)), dtype=float)
    model_classes = [str(c) for c in model.steps[-1][1].classes_]
    for j, cls in enumerate(model_classes):
        if cls in classes:
            out[:, classes.index(cls)] = proba[:, j]
    return out


def _cross_validate(
    E: np.ndarray, gene_ids: list[str], y: np.ndarray, classes: list[str],
    folds: list[dict[str, Any]], max_features: int, seed: int, pos_idx: int = 1,
) -> dict[str, Any]:
    """Run all models with in-fold feature selection and collect OOF predictions."""
    n_samples = len(y)
    y_idx = np.array([classes.index(str(v)) for v in y], dtype=int)
    n_classes = len(classes)
    n_models = len(MODEL_KEYS)
    proba_sum = {key: np.zeros((n_samples, n_classes), dtype=float) for key in MODEL_KEYS}
    proba_count = {key: np.zeros(n_samples, dtype=float) for key in MODEL_KEYS}
    seen = np.zeros(n_samples, dtype=float)
    fold_rows: list[dict[str, Any]] = []
    feature_rows: list[dict[str, Any]] = []
    repeat_metrics: list[dict[str, Any]] = []
    repeat_pred: dict[int, dict[str, np.ndarray]] = {}

    for fold_info in folds:
        train_idx = fold_info["train"]
        test_idx = fold_info["test"]
        repeat = int(fold_info["repeat"])
        fold = int(fold_info["fold"])
        f_values = _anova_f(E[:, train_idx], y_idx[train_idx], n_classes)
        k = int(max(1, min(max_features, len(train_idx) - 2, len(gene_ids))))
        order = np.lexsort((np.asarray(gene_ids), -f_values))[:k]
        selected = order.tolist()
        for rank, gene_i in enumerate(selected, 1):
            feature_rows.append({
                "repeat": repeat, "fold": fold, "rank": rank,
                "gene_id": gene_ids[gene_i], "univariate_f": float(f_values[gene_i]),
            })
        X_train = E[np.ix_(selected, train_idx)].T
        X_test = E[np.ix_(selected, test_idx)].T
        y_train = y_idx[train_idx]
        for key in MODEL_KEYS:
            model = _make_model(key, int(seed))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                model.fit(X_train, y_train)
            proba = _proba_matrix(model, X_test, [str(c) for c in range(n_classes)])
            # model classes are integer encoded (0..C-1) -> map to class index order
            for local_i, sample_i in enumerate(test_idx):
                proba_sum[key][sample_i] += proba[local_i]
                proba_count[key][sample_i] += 1.0
                if repeat not in repeat_pred:
                    repeat_pred[repeat] = {k2: np.zeros((n_samples, n_classes)) for k2 in MODEL_KEYS}
                repeat_pred[repeat][key][sample_i] = proba[local_i]
        for sample_i in test_idx:
            seen[sample_i] += 1.0
        # per-repeat OOF assembled after loop (below); record membership only
        fold_rows.append({"repeat": repeat, "fold": fold, "n_test": int(len(test_idx)),
                          "n_train": int(len(train_idx)), "n_features": k})

    # OOF probabilities averaged over repeats
    oof_proba = {}
    for key in MODEL_KEYS:
        denom = np.where(proba_count[key] > 0, proba_count[key], 1.0)
        oof_proba[key] = proba_sum[key] / denom[:, None]

    # per-repeat metrics (assembled from predictions recorded during folds)
    metric_rows: list[dict[str, Any]] = []
    for repeat, preds in sorted(repeat_pred.items()):
        for key in MODEL_KEYS:
            proba = preds[key]
            # samples missing in this repeat (should not happen) get zeros
            metrics = _binary_or_macro_metrics(y_idx, proba, n_classes, pos_idx=pos_idx)
            metric_rows.append({"repeat": repeat, "model": key, **metrics})
    return {
        "oof_proba": oof_proba,
        "folds": fold_rows,
        "features": feature_rows,
        "repeat_metrics": metric_rows,
    }


def _binary_or_macro_metrics(y_idx: np.ndarray, proba: np.ndarray, n_classes: int,
                             pos_idx: int = 1) -> dict[str, float]:
    from sklearn.metrics import (accuracy_score, average_precision_score, f1_score,
                                 roc_auc_score)
    n = len(y_idx)
    if n_classes == 2:
        pos_idx = int(pos_idx) % 2
        other_idx = 1 - pos_idx
        y_bin = (y_idx == pos_idx).astype(int)
        p = proba[:, pos_idx]
        pred_bin = (p >= 0.5).astype(int)
        pred = np.where(pred_bin == 1, pos_idx, other_idx)
        auc = float(roc_auc_score(y_bin, p)) if len(set(y_bin.tolist())) == 2 else float("nan")
        pr_auc = float(average_precision_score(y_bin, p)) if len(set(y_bin.tolist())) == 2 else float("nan")
        tp = int(((pred == 1) & (y_bin == 1)).sum())
        tn = int(((pred == 0) & (y_bin == 0)).sum())
        fp = int(((pred == 1) & (y_bin == 0)).sum())
        fn = int(((pred == 0) & (y_bin == 1)).sum())
        sensitivity = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
        specificity = tn / (tn + fp) if (tn + fp) > 0 else float("nan")
        return {
            "auc": auc, "pr_auc": pr_auc,
            "accuracy": float(accuracy_score(y_idx, pred)),
            "sensitivity": float(sensitivity), "specificity": float(specificity),
            "f1": float(f1_score(y_bin, pred_bin, zero_division=0)),
            "brier": float(np.mean((p - y_bin) ** 2)),
        }
    pred = proba.argmax(axis=1)
    onehot = np.eye(n_classes)[y_idx]
    aucs, aps = [], []
    for k in range(n_classes):
        yk = (y_idx == k).astype(int)
        if len(set(yk.tolist())) == 2:
            aucs.append(float(roc_auc_score(yk, proba[:, k])))
            aps.append(float(average_precision_score(yk, proba[:, k])))
    sensitivities, specificities = [], []
    for k in range(n_classes):
        tp = int(((pred == k) & (y_idx == k)).sum())
        fn = int(((pred != k) & (y_idx == k)).sum())
        tn = int(((pred != k) & (y_idx != k)).sum())
        fp = int(((pred == k) & (y_idx != k)).sum())
        sensitivities.append(tp / (tp + fn) if (tp + fn) > 0 else float("nan"))
        specificities.append(tn / (tn + fp) if (tn + fp) > 0 else float("nan"))
    return {
        "auc": float(np.mean(aucs)) if aucs else float("nan"),
        "pr_auc": float(np.mean(aps)) if aps else float("nan"),
        "accuracy": float(accuracy_score(y_idx, pred)),
        "sensitivity": float(np.nanmean(sensitivities)) if sensitivities else float("nan"),
        "specificity": float(np.nanmean(specificities)) if specificities else float("nan"),
        "f1": float(f1_score(y_idx, pred, average="macro", zero_division=0)),
        "brier": float(np.mean(np.sum((proba - onehot) ** 2, axis=1))),
    }


def _fast_auc(y_bin: np.ndarray, score: np.ndarray) -> float:
    pos = y_bin == 1
    n_pos = int(pos.sum())
    n_neg = int(len(y_bin) - n_pos)
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(np.asarray(score, dtype=float), kind="mergesort")
    ranks = np.empty(len(score), dtype=float)
    ranks[order] = np.arange(1, len(score) + 1, dtype=float)
    # average ranks for ties
    sorted_scores = np.asarray(score, dtype=float)[order]
    i = 0
    n = len(sorted_scores)
    while i < n:
        j = i + 1
        while j < n and sorted_scores[j] == sorted_scores[i]:
            j += 1
        if j - i > 1:
            ranks[order[i:j]] = (i + 1 + j) / 2.0
        i = j
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def _bootstrap_auc_ci(y_idx: np.ndarray, p: np.ndarray, n_classes: int, seed: int) -> tuple[float, float]:
    n = len(y_idx)
    if n_classes != 2 or len(set(y_idx.tolist())) < 2:
        return float("nan"), float("nan")
    rng = np.random.default_rng(int(seed) + 77003)
    vals: list[float] = []
    for _ in range(BOOTSTRAP_CI_B):
        idx = rng.integers(0, n, size=n)
        yb = y_idx[idx]
        if len(set(yb.tolist())) < 2:
            continue
        auc_val = _fast_auc(yb, p[idx])
        if math.isfinite(auc_val):
            vals.append(auc_val)
    if len(vals) < 10:
        return float("nan"), float("nan")
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return float(lo), float(hi)


def _roc_pr_curves(y_idx: np.ndarray, proba: np.ndarray, n_classes: int, class_labels: list[str],
                   pos_idx: int = 1) -> tuple[list[dict], list[dict]]:
    from sklearn.metrics import precision_recall_curve, roc_curve
    roc_rows: list[dict] = []
    pr_rows: list[dict] = []
    if n_classes == 2:
        pos_idx = int(pos_idx) % 2
        y_bin = (y_idx == pos_idx).astype(int)
        p = proba[:, pos_idx]
        if len(set(y_bin.tolist())) == 2:
            fpr, tpr, thr = roc_curve(y_bin, p)
            for i in range(len(fpr)):
                roc_rows.append({"class": class_labels[pos_idx], "fpr": float(fpr[i]), "tpr": float(tpr[i]),
                                 "threshold": float(thr[i]) if np.isfinite(thr[i]) else float("nan")})
            prec, rec, _ = precision_recall_curve(y_bin, p)
            for i in range(len(rec)):
                pr_rows.append({"class": class_labels[pos_idx], "recall": float(rec[i]), "precision": float(prec[i])})
        return roc_rows, pr_rows
    for k in range(n_classes):
        yk = (y_idx == k).astype(int)
        if len(set(yk.tolist())) < 2:
            continue
        fpr, tpr, thr = roc_curve(yk, proba[:, k])
        for i in range(len(fpr)):
            roc_rows.append({"class": class_labels[k], "fpr": float(fpr[i]), "tpr": float(tpr[i]),
                             "threshold": float(thr[i]) if np.isfinite(thr[i]) else float("nan")})
        prec, rec, _ = precision_recall_curve(yk, proba[:, k])
        for i in range(len(rec)):
            pr_rows.append({"class": class_labels[k], "recall": float(rec[i]), "precision": float(prec[i])})
    return roc_rows, pr_rows


# --------------------------------------------------------------------------- importance / stability
def _fit_standardized(E_pool: np.ndarray):
    from sklearn.preprocessing import StandardScaler

    scaler = StandardScaler()
    Z = scaler.fit_transform(E_pool.T)
    return Z, scaler


def _full_feature_models(
    E_pool: np.ndarray, y_idx: np.ndarray, n_classes: int, seed: int,
) -> dict[str, Any]:
    """Full-data L2/enet coefficients and RF importance on the fixed pool features."""
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression

    Z, _ = _fit_standardized(E_pool)
    out: dict[str, Any] = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        l2 = LogisticRegression(alpha=1.0, l1_ratio=0.0, solver="lbfgs", max_iter=2000)
        l2.fit(Z, y_idx)
        enet = LogisticRegression(alpha=1.0, l1_ratio=0.5, solver="saga", max_iter=5000,
                                  tol=1e-3, random_state=int(seed))
        enet.fit(Z, y_idx)
        rf = RandomForestClassifier(n_estimators=RF_TREES, min_samples_leaf=2,
                                    max_features="sqrt", random_state=int(seed), n_jobs=1)
        rf.fit(Z, y_idx)
    if n_classes == 2:
        out["l2_coef"] = l2.coef_.reshape(-1)
        out["enet_coef"] = enet.coef_.reshape(-1)
    else:
        out["l2_coef"] = l2.coef_.mean(axis=0)
        out["enet_coef"] = enet.coef_.mean(axis=0)
    out["rf_importance"] = rf.feature_importances_
    return out


def _elastic_net_path(E_pool: np.ndarray, y_idx: np.ndarray, n_classes: int, seed: int) -> list[dict[str, Any]]:
    from sklearn.linear_model import LogisticRegression

    Z, _ = _fit_standardized(E_pool)
    alphas = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0]
    rows: list[dict[str, Any]] = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for alpha in alphas:
            model = LogisticRegression(alpha=float(alpha), l1_ratio=0.5, solver="saga",
                                       max_iter=5000, tol=1e-3, random_state=int(seed))
            try:
                model.fit(Z, y_idx)
                coefs = model.coef_ if n_classes == 2 else model.coef_.mean(axis=0, keepdims=True)
                coef_vec = coefs.reshape(-1) if n_classes == 2 else coefs.reshape(-1)
            except Exception:  # noqa: BLE001
                coef_vec = np.zeros(E_pool.shape[0], dtype=float)
            if n_classes > 2:
                coef_vec = np.asarray(coef_vec, dtype=float).reshape(n_classes, -1).mean(axis=0)
            for j, coef in enumerate(np.asarray(coef_vec, dtype=float).reshape(-1)):
                rows.append({"alpha": float(alpha), "feature_index": int(j),
                             "coefficient": float(coef), "abs_coefficient": float(abs(coef)),
                             "selected": bool(abs(coef) > 1e-8)})
    return rows


def _stability_selection(
    E_pool: np.ndarray, y_idx: np.ndarray, n_classes: int, seed: int, n_boot: int = BOOTSTRAP_B,
) -> dict[str, Any]:
    from sklearn.linear_model import LogisticRegression

    n_samples = E_pool.shape[1]
    n_features = E_pool.shape[0]
    rng = np.random.default_rng(int(seed) + 31337)
    classes = sorted(set(y_idx.tolist()))
    selected_count = np.zeros(n_features, dtype=float)
    coef_sum = np.zeros(n_features, dtype=float)
    coef_sq = np.zeros(n_features, dtype=float)
    n_ok = 0
    for _ in range(int(n_boot)):
        idx_parts = []
        for cls in classes:
            cls_idx = np.flatnonzero(y_idx == cls)
            if len(cls_idx):
                idx_parts.append(rng.choice(cls_idx, size=len(cls_idx), replace=True))
        idx = np.concatenate(idx_parts) if idx_parts else np.arange(n_samples)
        if len(set(y_idx[idx].tolist())) < 2:
            continue
        Z_boot, _ = _fit_standardized(E_pool[:, idx])
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                model = LogisticRegression(alpha=1.0, l1_ratio=0.5, solver="saga",
                                           max_iter=5000, tol=1e-3, random_state=int(seed))
                model.fit(Z_boot, y_idx[idx])
            if n_classes == 2:
                coef = model.coef_.reshape(-1)
            else:
                coef = model.coef_.mean(axis=0).reshape(-1)
        except Exception:  # noqa: BLE001
            continue
        coef = np.asarray(coef, dtype=float)
        selected_count += (np.abs(coef) > 1e-8).astype(float)
        coef_sum += coef
        coef_sq += coef ** 2
        n_ok += 1
    denom = float(max(n_ok, 1))
    mean_coef = coef_sum / denom
    var_coef = np.maximum(coef_sq / denom - mean_coef ** 2, 0.0)
    return {
        "frequency": selected_count / denom,
        "mean_coef": mean_coef,
        "sd_coef": np.sqrt(var_coef),
        "n_boot": n_ok,
    }


# --------------------------------------------------------------------------- calibration / decision
def _calibration_table(y_idx: np.ndarray, p: np.ndarray, n_bins: int = 3) -> list[dict[str, Any]]:
    n = len(y_idx)
    if n == 0:
        return []
    order = np.argsort(p, kind="mergesort")
    bins = np.array_split(order, int(max(1, min(n_bins, n))))
    rows = []
    for b, idx in enumerate(bins, 1):
        if len(idx) == 0:
            continue
        rows.append({
            "bin": b, "n": int(len(idx)),
            "mean_predicted": float(np.mean(p[idx])),
            "observed_rate": float(np.mean(y_idx[idx])),
            "min_predicted": float(np.min(p[idx])),
            "max_predicted": float(np.max(p[idx])),
        })
    return rows


def _decision_curve(y_idx: np.ndarray, p: np.ndarray) -> list[dict[str, Any]]:
    n = len(y_idx)
    if n == 0 or len(set(y_idx.tolist())) < 2:
        return []
    prevalence = float(np.mean(y_idx))
    rows = []
    for thr in np.linspace(0.01, 0.99, 25):
        pred = (p >= thr).astype(int)
        tp = float(((pred == 1) & (y_idx == 1)).sum())
        fp = float(((pred == 1) & (y_idx == 0)).sum())
        nb_model = tp / n - fp / n * (thr / (1.0 - thr))
        nb_all = prevalence - (1.0 - prevalence) * (thr / (1.0 - thr))
        rows.append({
            "threshold": float(thr), "net_benefit_model": float(nb_model),
            "net_benefit_treat_all": float(nb_all), "net_benefit_treat_none": 0.0,
        })
    return rows


# --------------------------------------------------------------------------- output registry
class _Output:
    def __init__(self, package: Path):
        self.package = Path(package)
        self.base_dir = self.package / BASE_REL
        self.base_dir.mkdir(parents=True, exist_ok=True)
        (self.base_dir / "tables").mkdir(parents=True, exist_ok=True)
        (self.base_dir / "figures").mkdir(parents=True, exist_ok=True)
        self.figures: list[dict] = []
        self.tables: list[dict] = []
        self._fig_ids: set[str] = set()
        self._table_ids: set[str] = set()

    def add_table(self, frame: pd.DataFrame, name: str, table_id: str, title: str, caption: str) -> dict:
        if table_id in self._table_ids:
            raise ValueError(f"duplicate table id: {table_id}")
        self._table_ids.add(table_id)
        path = self.base_dir / "tables" / f"{name}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False, na_rep="NA")
        record = {
            "id": table_id, "path": _rel(path, self.package), "title": title,
            "caption": caption, "rows": int(len(frame)), "columns": int(len(frame.columns)),
        }
        self.tables.append(record)
        return record

    def add_figure(self, plt, fig, name: str, figure_id: str, title: str, caption: str, how_to: str,
                   method: str, params: dict, table_ids: list[str]) -> dict:
        if figure_id in self._fig_ids:
            raise ValueError(f"duplicate figure id: {figure_id}")
        self._fig_ids.add(figure_id)
        saved = _save_fig(plt, fig, self.base_dir / "figures" / name)
        record = {
            "id": figure_id, "title": title, "caption": caption, "how_to": how_to,
            "png": _rel(saved["png"], self.package), "pdf": _rel(saved["pdf"], self.package),
            "method": method, "params": _jsonable(params), "tables": list(table_ids),
        }
        self.figures.append(record)
        return record


# --------------------------------------------------------------------------- figure helpers
def _group_colors(levels: list[str]) -> dict[str, str]:
    return {level: theme.categorical(i) for i, level in enumerate(levels)}


def _short_label(text: str, width: int = 24) -> str:
    text = str(text)
    return text if len(text) <= width else text[: width - 1] + "…"


def _draw_marker_heatmap(plt, matrix: np.ndarray, samples: list[str], groups: pd.Series,
                         levels: list[str], row_labels: list[str], title: str) -> Any:
    from matplotlib.patches import Patch

    n_rows, n_cols = matrix.shape
    fig = plt.figure(figsize=(max(6.4, min(14.0, 0.30 * n_cols + 3.0)),
                              max(4.2, min(11.0, 0.26 * n_rows + 2.6))))
    grid = fig.add_gridspec(2, 1, height_ratios=[0.045, 1.0], hspace=0.03)
    ax_bar = fig.add_subplot(grid[0])
    ax = fig.add_subplot(grid[1], sharex=ax_bar)
    level_index = {lev: i for i, lev in enumerate(levels)}
    bar = np.array([[level_index.get(str(groups.get(s, "all")), 0) for s in samples]])
    from matplotlib.colors import ListedColormap

    bar_cmap = ListedColormap([theme.categorical(i) for i in range(max(1, len(levels)))])
    ax_bar.imshow(bar, aspect="auto", cmap=bar_cmap, vmin=-0.5,
                  vmax=max(0.5, len(levels) - 0.5), interpolation="nearest")
    ax_bar.set_yticks([])
    ax_bar.set_xticks([])
    for spine in ax_bar.spines.values():
        spine.set_visible(False)
    handles = [Patch(facecolor=_group_colors(levels)[lev], label=str(lev)) for lev in levels]
    if handles:
        ax_bar.legend(handles=handles, bbox_to_anchor=(1.01, 0.5), loc="center left",
                      frameon=False, fontsize=theme.type_scale("legend"))
    cmap = theme.diverging_cmap().copy()
    if hasattr(cmap, "with_extremes"):
        cmap = cmap.with_extremes(bad="#f1eee7")
    else:  # pragma: no cover
        cmap.set_bad(color="#f1eee7")
    im = ax.imshow(np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap,
                   vmin=-2.5, vmax=2.5, interpolation="nearest")
    ax.set_yticks(np.arange(len(row_labels)))
    ax.set_yticklabels(row_labels, fontsize=theme.type_scale("note"))
    step = max(1, int(math.ceil(n_cols / 40)))
    ax.set_xticks(np.arange(n_cols))
    ax.set_xticklabels([samples[i] if i % step == 0 else "" for i in range(n_cols)],
                       rotation=90, fontsize=theme.type_scale("note"))
    ax.set_xlabel("Samples (grouped)")
    ax.set_ylabel("Marker")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, shrink=0.75, label="Row z-score")
    fig.subplots_adjust(left=0.26, right=0.80, top=0.87, bottom=0.22)
    return fig


def _proto_curves(plt, curves: dict[str, tuple[np.ndarray, np.ndarray]], *, xlabel: str, ylabel: str,
                  title: str, diagonal: bool = False) -> Any:
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    for i, (name, (x, y)) in enumerate(curves.items()):
        ax.plot(x, y, color=theme.categorical(i), linewidth=theme.line_width("series"), label=name)
    if diagonal:
        ax.plot([0, 1], [0, 1], linestyle="--", color=theme.color("muted"),
                linewidth=theme.line_width("threshold"), label="Chance")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(True, alpha=0.35, linewidth=theme.line_width("grid"))
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              fontsize=theme.type_scale("legend"))
    fig.subplots_adjust(left=0.12, right=0.72, top=0.90, bottom=0.12)
    return fig


def _curve_from_proba(y_bin: np.ndarray, p: np.ndarray, kind: str) -> tuple[np.ndarray, np.ndarray]:
    from sklearn.metrics import precision_recall_curve, roc_curve

    if len(set(y_bin.tolist())) < 2:
        return np.array([0.0, 1.0]), np.array([0.0, 1.0])
    if kind == "roc":
        fpr, tpr, _ = roc_curve(y_bin, p)
        return fpr, tpr
    prec, rec, _ = precision_recall_curve(y_bin, p)
    return rec, prec


# --------------------------------------------------------------------------- figures
def _build_figures(plt, out: _Output, state: dict[str, Any], method: str) -> dict[str, str]:
    samples: list[str] = state["samples"]
    groups: pd.Series = state["groups"]
    levels: list[str] = state["levels"]
    classes: list[str] = state["classes"]
    y_idx: np.ndarray = state["y_idx"]
    pos_idx: int = state["pos_idx"]
    oof_proba: dict[str, np.ndarray] = state["oof_proba"]
    model_df: pd.DataFrame = state["model_df"]
    best_model: str = state["best_model"]
    importance_table: pd.DataFrame = state["importance_table"]
    top_markers: pd.DataFrame = state["top_markers"]
    expression_table: pd.DataFrame = state["expression_table"]
    correlation_matrix: pd.DataFrame = state["correlation_matrix"]
    enet_path: pd.DataFrame = state["enet_path"]
    calibration: pd.DataFrame = state["calibration"]
    decision: pd.DataFrame = state["decision"]
    pool_gene_ids: list[str] = state["pool_gene_ids"]
    gene_names: pd.Series = state["gene_names"]
    seed: int = state["seed"]
    fig_paths: dict[str, str] = {}
    y_bin = (y_idx == pos_idx).astype(int)
    model_order = list(model_df.sort_values("rank", kind="mergesort")["model"])

    def label_for(key: str) -> str:
        return _short_label(model_df.loc[model_df["model"] == key, "model_label"].iloc[0], 22)

    # 1. ROC overlay
    roc_curves = {}
    for key in model_order:
        p = oof_proba[key][:, pos_idx]
        roc_curves[label_for(key)] = _curve_from_proba(y_bin, p, "roc")
    fig = _proto_curves(plt, roc_curves, xlabel="False positive rate", ylabel="True positive rate",
                        title=f"Out-of-fold ROC curves (positive: {pos_label_safe(state)})", diagonal=True)
    best_auc = float(model_df.loc[model_df["model"] == best_model, "auc"].iloc[0])
    caption = (
        f"多模型 OOF ROC 曲线叠加：正类为 {state['pos_label']}，负类为 {state['neg_label']}。"
        f"共 {len(model_order)} 个模型，性能最优为 {label_for(best_model)}（AUC={best_auc:.3f}）；"
        f"每一条曲线均基于外层交叉验证折内选特征后的 OOF 预测概率，不包含特征选择泄漏。"
    )
    how_to = ("横轴为假阳性率、纵轴为真阳性率，曲线越靠近左上角判别能力越强；"
              "对角虚线为随机猜测；多模型叠加便于直接比较线性/非线性模型。")
    rec = out.add_figure(plt, fig, "roc_oof_overlay", "ml_roc_oof", "图：多模型 OOF ROC 曲线",
                         caption, how_to, method,
                         {"positive_class": state["pos_label"], "n_models": len(model_order),
                          "best_model": best_model, "best_auc": best_auc},
                         ["ml_model_comparison", "ml_roc_data"])
    fig_paths["roc"] = rec["png"]

    # 2. PR overlay
    pr_curves = {}
    for key in model_order:
        p = oof_proba[key][:, pos_idx]
        pr_curves[label_for(key)] = _curve_from_proba(y_bin, p, "pr")
    fig = _proto_curves(plt, pr_curves, xlabel="Recall", ylabel="Precision",
                        title=f"Out-of-fold precision-recall curves (positive: {pos_label_safe(state)})")
    best_pr = float(model_df.loc[model_df["model"] == best_model, "pr_auc"].iloc[0])
    caption = (
        f"多模型 OOF 精确率-召回率（PR）曲线：正类 {state['pos_label']}，样本 {len(samples)} 个、"
        f"阳性 {int(y_bin.sum())} 个。性能最优模型 {label_for(best_model)} 的 PR-AUC={best_pr:.3f}；"
        f"PR 曲线对类别不平衡更敏感，数值见 ml_model_comparison.tsv。"
    )
    how_to = ("横轴为召回率、纵轴为精确率；曲线下面积越大越好；"
              "曲线起点对应阳性先验比例，可作为随机基线参考。")
    rec = out.add_figure(plt, fig, "pr_oof_overlay", "ml_pr_oof", "图：多模型 OOF PR 曲线",
                         caption, how_to, method,
                         {"positive_class": state["pos_label"], "best_model": best_model,
                          "best_pr_auc": best_pr}, ["ml_model_comparison", "ml_pr_data"])
    fig_paths["pr"] = rec["png"]

    # 3. model comparison bar
    fig, ax = plt.subplots(figsize=(6.8, 4.8))
    order_df = model_df.sort_values("rank", kind="mergesort")
    y_pos = np.arange(len(order_df))
    aucs = order_df["auc"].to_numpy(dtype=float)
    ci_lo = order_df["auc_ci_low"].to_numpy(dtype=float)
    ci_hi = order_df["auc_ci_high"].to_numpy(dtype=float)
    xerr = None
    if np.isfinite(ci_lo).any() and np.isfinite(ci_hi).any():
        low = np.where(np.isfinite(ci_lo), np.maximum(aucs - ci_lo, 0.0), np.nan)
        high = np.where(np.isfinite(ci_hi), np.maximum(ci_hi - aucs, 0.0), np.nan)
        xerr = np.vstack([np.nan_to_num(low), np.nan_to_num(high)])
    ax.barh(y_pos, np.nan_to_num(aucs), color=theme.color("accent"), alpha=0.85, height=0.55,
            label="AUC (OOF)")
    if xerr is not None:
        ax.errorbar(np.nan_to_num(aucs), y_pos, xerr=xerr, fmt="none", ecolor=theme.color("ink"),
                    elinewidth=0.9, capsize=2.5)
    ax.scatter(np.nan_to_num(order_df["pr_auc"].to_numpy(dtype=float)), y_pos,
               color=theme.categorical(2), s=theme.marker("point_large"), zorder=3, label="PR-AUC")
    for i, row in enumerate(order_df.itertuples()):
        if math.isfinite(float(row.auc)):
            ax.text(min(float(row.auc) + 0.02, 1.03), i, f"{float(row.auc):.3f}",
                    va="center", fontsize=theme.type_scale("annotation"), color=theme.color("ink"))
    ax.set_yticks(y_pos)
    ax.set_yticklabels([_short_label(lbl, 24) for lbl in order_df["model_label"]])
    ax.invert_yaxis()
    ax.set_xlim(0, 1.12)
    ax.set_xlabel("Score")
    ax.set_title("Model comparison (out-of-fold AUC with 95% CI and PR-AUC)")
    ax.grid(True, axis="x", alpha=0.3, linewidth=theme.line_width("grid"))
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              fontsize=theme.type_scale("legend"))
    fig.subplots_adjust(left=0.26, right=0.74, top=0.90, bottom=0.14)
    caption = (
        f"模型性能对比条形图：{len(order_df)} 个模型按 OOF AUC 排序；柱为 AUC（误差棒为 "
        f"{BOOTSTRAP_CI_B} 次 bootstrap 95% 置信区间），圆点为 PR-AUC；最优模型为 {label_for(best_model)}"
        f"（AUC={best_auc:.3f}，PR-AUC={best_pr:.3f}）。所有指标同时写入 ml_model_comparison.tsv。"
    )
    how_to = ("纵向由上到下按 AUC 从高到低排列；柱越长、误差棒越短说明判别越稳定；"
              "圆点越靠右说明精确率-召回率权衡越好。")
    rec = out.add_figure(plt, fig, "model_comparison", "ml_model_comparison_fig",
                         "图：模型性能对比（AUC/PR-AUC）", caption, how_to, method,
                         {"n_models": len(order_df), "best_model": best_model, "best_auc": best_auc},
                         ["ml_model_comparison"])
    fig_paths["comparison"] = rec["png"]

    # 4. confusion matrix (best model)
    from sklearn.metrics import confusion_matrix

    pred_best = oof_proba[best_model].argmax(axis=1)
    cm = confusion_matrix(y_idx, pred_best, labels=np.arange(len(classes)))
    fig, ax = plt.subplots(figsize=(max(4.6, 1.1 * len(classes) + 2.6), max(4.2, 1.0 * len(classes) + 2.4)))
    im = ax.imshow(cm, cmap=theme.continuous_cmap(), aspect="auto", interpolation="nearest")
    for i in range(cm.shape[0]):
        for j in range(cm.shape[1]):
            ax.text(j, i, str(int(cm[i, j])), ha="center", va="center",
                    color=theme.color("ink"), fontsize=theme.type_scale("annotation"))
    ax.set_xticks(np.arange(len(classes)))
    ax.set_yticks(np.arange(len(classes)))
    ax.set_xticklabels([str(c) for c in classes], rotation=30, ha="right")
    ax.set_yticklabels([str(c) for c in classes])
    ax.set_xlabel("Predicted label")
    ax.set_ylabel("True label")
    ax.set_title(f"OOF confusion matrix - {label_for(best_model)} (n={len(samples)})")
    fig.colorbar(im, ax=ax, shrink=0.8, label="Count")
    fig.subplots_adjust(left=0.20, right=0.90, top=0.88, bottom=0.20)
    total = int(cm.sum())
    correct = int(np.trace(cm))
    caption = (
        f"最优模型 {label_for(best_model)} 的 OOF 混淆矩阵：共 {total} 个样本，"
        f"预测正确 {correct} 个（准确率={correct / total:.3f}，n={len(samples)}）；"
        f"单元格数字为真实类别与预测类别的样本计数，明细逐模型见 ml_confusion_matrix.tsv。"
    )
    how_to = ("行是真实分组、列是模型预测分组；对角线为正确分类，非对角线为误分类；"
              "颜色越深表示该单元格样本数越多。")
    rec = out.add_figure(plt, fig, "confusion_matrix_best", "ml_confusion_matrix",
                         "图：最优模型 OOF 混淆矩阵", caption, how_to, method,
                         {"model": best_model, "n_samples": len(samples),
                          "accuracy": correct / total if total else 0.0},
                         ["ml_confusion_matrix"])
    fig_paths["confusion"] = rec["png"]

    # 5. calibration curve
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    for i, key in enumerate(model_order):
        sub = calibration[calibration["model"] == key]
        if sub.empty:
            continue
        ax.plot(sub["mean_predicted"], sub["observed_rate"], marker="o",
                color=theme.categorical(i), linewidth=theme.line_width("series"),
                markersize=theme.marker("point") ** 0.5, label=label_for(key))
    ax.plot([0, 1], [0, 1], linestyle="--", color=theme.color("muted"),
            linewidth=theme.line_width("threshold"), label="Perfect calibration")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Mean predicted probability")
    ax.set_ylabel("Observed positive fraction")
    ax.set_title("Out-of-fold calibration curves")
    ax.grid(True, alpha=0.35, linewidth=theme.line_width("grid"))
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              fontsize=theme.type_scale("legend"))
    fig.subplots_adjust(left=0.12, right=0.70, top=0.90, bottom=0.12)
    caption = (
        f"OOF 校准曲线：按预测概率分位数将 {len(samples)} 个样本分为至多 3 个分箱，"
        f"比较各模型平均预测概率与观测阳性比例；对角虚线为完美校准；"
        f"共 {len(model_order)} 个模型，分箱数值见 ml_calibration.tsv。"
    )
    how_to = ("横轴为模型给出的平均预测概率、纵轴为该分箱中真实阳性比例；点越贴近对角线说明概率校准越好；"
              "小样本时分箱点很少，仅作探索性参考。")
    rec = out.add_figure(plt, fig, "calibration_curves", "ml_calibration_fig",
                         "图：OOF 校准曲线", caption, how_to, method,
                         {"n_models": len(model_order), "n_bins": 3},
                         ["ml_calibration"])
    fig_paths["calibration"] = rec["png"]

    # 6. decision curve (best model)
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    if not decision.empty:
        ax.plot(decision["threshold"], decision["net_benefit_model"], color=theme.color("accent"),
                linewidth=theme.line_width("series"), label=f"Model ({label_for(best_model)})")
        ax.plot(decision["threshold"], decision["net_benefit_treat_all"], color=theme.categorical(2),
                linewidth=theme.line_width("series"), linestyle="-.", label="Treat all")
        ax.plot(decision["threshold"], decision["net_benefit_treat_none"], color=theme.color("muted"),
                linewidth=theme.line_width("threshold"), linestyle="--", label="Treat none")
        ax.set_ylim(-0.15, max(0.2, float(decision["net_benefit_model"].max()) * 1.1 + 0.05))
    ax.set_xlim(0.01, 0.99)
    ax.set_xlabel("Threshold probability")
    ax.set_ylabel("Net benefit")
    ax.set_title("Decision curve analysis (best model)")
    ax.grid(True, alpha=0.35, linewidth=theme.line_width("grid"))
    ax.legend(loc="upper right", frameon=False, fontsize=theme.type_scale("legend"))
    fig.subplots_adjust(left=0.12, right=0.96, top=0.90, bottom=0.12)
    max_nb = float(decision["net_benefit_model"].max()) if not decision.empty else float("nan")
    caption = (
        f"决策曲线分析（最优模型 {label_for(best_model)}）：在 0.01-0.99 阈值范围内计算净获益，"
        f"最大净获益={max_nb:.3f}；对比全治疗与不治疗两条基线；数值见 ml_decision_curve.tsv。"
    )
    how_to = ("横轴为决策阈值概率，纵轴为净获益；模型曲线高于两条基线（全治疗/不治疗）的阈值区间"
              "提示在该阈值下使用模型决策可能带来净获益；仅探索性，不构成临床建议。")
    rec = out.add_figure(plt, fig, "decision_curve", "ml_decision_curve_fig",
                         "图：决策曲线分析", caption, how_to, method,
                         {"model": best_model, "max_net_benefit": max_nb},
                         ["ml_decision_curve"])
    fig_paths["decision"] = rec["png"]

    # 7. elastic-net coefficient path
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    path = enet_path.copy()
    if not path.empty:
        pivot = path.pivot_table(index="feature_index", columns="alpha", values="coefficient", aggfunc="first")
        max_abs = pivot.abs().max(axis=1).sort_values(ascending=False, kind="mergesort")
        top_idx = [int(i) for i in max_abs.index[:min(10, len(max_abs))]]
        alpha_vals = sorted(pivot.columns.tolist())
        for i, feat_i in enumerate(top_idx):
            gene_id = pool_gene_ids[feat_i] if feat_i < len(pool_gene_ids) else str(feat_i)
            name = _short_label(str(gene_names.get(gene_id, gene_id)), 20)
            ax.plot(alpha_vals, pivot.loc[feat_i, alpha_vals].to_numpy(dtype=float), marker="o",
                    markersize=2.5, color=theme.categorical(i), linewidth=theme.line_width("series"),
                    label=name)
    ax.axhline(0.0, color=theme.color("muted"), linewidth=theme.line_width("threshold"))
    ax.set_xscale("log")
    ax.set_xlabel("Elastic-net alpha (log scale)")
    ax.set_ylabel("Coefficient")
    ax.set_title("Elastic-net coefficient path (top features)")
    ax.grid(True, alpha=0.3, linewidth=theme.line_width("grid"))
    if not enet_path.empty:
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
                  fontsize=theme.type_scale("annotation"))
    fig.subplots_adjust(left=0.13, right=0.70, top=0.90, bottom=0.13)
    n_alpha = int(enet_path["alpha"].nunique()) if not enet_path.empty else 0
    n_feat_path = int(enet_path["feature_index"].nunique()) if not enet_path.empty else 0
    caption = (
        f"弹性网逻辑回归系数路径：l1_ratio=0.5，{n_alpha} 个 alpha 取值 × {n_feat_path} 个候选特征"
        f"（候选池 {len(pool_gene_ids)} 个基因，展示 |系数| 最大的前 10 个特征）；"
        f"系数随 alpha 增大逐渐收缩，反映了特征选择的稳定性与方向。"
    )
    how_to = ("横轴为对数刻度的正则化强度 alpha（越大惩罚越强），纵轴为标准化特征系数；"
              "曲线晚收缩到 0 的特征更稳健；系数正负表示相对正类的表达方向。")
    rec = out.add_figure(plt, fig, "enet_path", "ml_enet_path_fig",
                         "图：弹性网系数路径", caption, how_to, method,
                         {"l1_ratio": 0.5, "n_alpha": n_alpha, "n_pool_features": len(pool_gene_ids)},
                         ["ml_enet_path", "ml_feature_importance"])
    fig_paths["enet_path"] = rec["png"]

    # 8. stability vs importance scatter
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    imp = importance_table.copy()
    if not imp.empty:
        direction_colors = {
            "positive": theme.up_color(), "negative": theme.down_color(),
            "unstable": theme.neutral_color(),
        }
        colors = [direction_colors.get(str(d), theme.neutral_color()) for d in imp["direction"]]
        sizes = 18 + 40 * imp["stability_frequency"].to_numpy(dtype=float)
        ax.scatter(imp["stability_frequency"], imp["rf_importance"], c=colors, s=sizes,
                   alpha=0.85, edgecolors="white", linewidths=0.4)
        for rank_i, row in imp.head(min(8, len(imp))).iterrows():
            label = _short_label(str(row["gene_name"]), 18)
            ax.annotate(label, (float(row["stability_frequency"]), float(row["rf_importance"])),
                        xytext=(4, 3), textcoords="offset points",
                        fontsize=theme.type_scale("note"), color=theme.color("ink"))
        from matplotlib.lines import Line2D

        handles = [Line2D([0], [0], marker="o", color="none", markerfacecolor=col, markersize=6,
                          label=f"{lab} coefficient") for lab, col in direction_colors.items()]
        ax.legend(handles=handles, loc="lower right", frameon=False,
                  fontsize=theme.type_scale("annotation"))
    ax.set_xlim(-0.03, 1.05)
    ax.set_xlabel("Elastic-net bootstrap selection frequency")
    ax.set_ylabel("Random forest importance")
    ax.set_title("Feature stability selection and importance")
    ax.grid(True, alpha=0.3, linewidth=theme.line_width("grid"))
    fig.subplots_adjust(left=0.13, right=0.96, top=0.90, bottom=0.13)
    top_freq = float(imp["stability_frequency"].max()) if not imp.empty else 0.0
    caption = (
        f"特征稳定性选择与重要性散点图：对候选池 {len(pool_gene_ids)} 个基因做 {BOOTSTRAP_B} 次"
        f"分层 bootstrap 弹性网拟合（l1_ratio=0.5），横轴为被选频率、纵轴为全数据随机森林重要性，"
        f"点大小与 |平均系数| 相关、颜色表示系数方向；最高稳定性频率={top_freq:.3f}。"
    )
    how_to = ("越靠右说明该基因在不同重抽样中被弹性网反复选中（稳定），越靠上说明随机森林越依赖它；"
              "右上角且颜色一致的特征是优先候选标志物；方向按正类定义（正=在正类中更高）。")
    rec = out.add_figure(plt, fig, "stability_importance", "ml_stability_selection_fig",
                         "图：特征稳定性选择与重要性", caption, how_to, method,
                         {"n_boot": BOOTSTRAP_B, "l1_ratio": 0.5, "n_pool_features": len(pool_gene_ids)},
                         ["ml_feature_importance", "ml_top_markers"])
    fig_paths["stability"] = rec["png"]

    # 9. top marker boxplots
    box_markers = top_markers.head(min(6, len(top_markers)))[["gene_id", "gene_name"]].values.tolist()
    if box_markers:
        n_cols = min(3, len(box_markers))
        n_rows = int(math.ceil(len(box_markers) / n_cols))
        fig, axes = plt.subplots(n_rows, n_cols, figsize=(max(6.4, 2.4 * n_cols + 1.2),
                                                           max(3.6, 2.6 * n_rows + 1.0)), squeeze=False)
        rng = np.random.default_rng(int(seed) + 555)
        for idx, (gid, gname) in enumerate(box_markers):
            ax = axes[idx // n_cols][idx % n_cols]
            sub = expression_table[expression_table["gene_id"] == gid]
            data = [sub.loc[sub["group"] == lev, "expression"].to_numpy(dtype=float) for lev in levels]
            positions = np.arange(1, len(levels) + 1)
            bp = ax.boxplot(data, positions=positions, widths=0.55, patch_artist=True,
                            showfliers=False, medianprops={"color": theme.color("ink"), "linewidth": 1.0})
            for patch, lev in zip(bp["boxes"], levels):
                patch.set_facecolor(_group_colors(levels)[lev])
                patch.set_alpha(0.35)
                patch.set_edgecolor(theme.color("spine"))
            for pos_i, vals in enumerate(data, 1):
                jitter = rng.uniform(-0.14, 0.14, size=len(vals))
                ax.scatter(np.full(len(vals), pos_i) + jitter, vals, s=10,
                           color=_group_colors(levels)[levels[pos_i - 1]], alpha=0.85,
                           edgecolors="white", linewidths=0.3, zorder=3)
            ax.set_xticks(positions)
            ax.set_xticklabels(levels, rotation=20, ha="right", fontsize=theme.type_scale("note"))
            ax.set_title(_short_label(str(gname), 22), fontsize=theme.type_scale("subtitle"))
            if idx % n_cols == 0:
                ax.set_ylabel("Expression")
            ax.grid(True, axis="y", alpha=0.3, linewidth=theme.line_width("grid"))
        for idx in range(len(box_markers), n_rows * n_cols):
            axes[idx // n_cols][idx % n_cols].axis("off")
        fig.suptitle("Top biomarker expression by group", fontsize=theme.type_scale("title"))
        fig.tight_layout(rect=(0, 0, 1, 0.95))
        top1 = top_markers.iloc[0]
        caption = (
            f"Top 标志物分组表达箱线图：展示排名前 {len(box_markers)} 的标志物在 {len(levels)} 个分组中的表达分布"
            f"（样本 {len(samples)} 个）；排名第一为 {top1['gene_name']}（{top1['gene_id']}），"
            f"单变量 F={float(top1['univariate_f']):.2f}，稳定性频率={float(top1['stability_frequency']):.3f}。"
        )
        how_to = ("每个面板为一个标志物，横轴为分组，箱体为四分位数、中位线为中位数，点为单个样本；"
                  "箱体分离程度提示该标志物区分组别的能力大小。")
        rec = out.add_figure(plt, fig, "top_markers_boxplots", "ml_top_markers_boxplots",
                             "图：Top 标志物分组表达箱线图", caption, how_to, method,
                             {"n_markers": len(box_markers), "n_groups": len(levels)},
                             ["ml_top_markers", "ml_marker_expression"])
        fig_paths["boxplots"] = rec["png"]

    # 10. top marker expression heatmap
    heat_markers = top_markers.head(min(12, len(top_markers)))[["gene_id", "gene_name"]].values.tolist()
    if heat_markers:
        ordered_samples = [s for lev in levels for s in samples if str(groups.get(s, "all")) == lev]
        ordered_samples += [s for s in samples if s not in set(ordered_samples)]
        sub = expression_table[expression_table["gene_id"].isin([g for g, _ in heat_markers])]
        mat = np.zeros((len(heat_markers), len(ordered_samples)), dtype=float)
        for i, (gid, _) in enumerate(heat_markers):
            vals = sub[sub["gene_id"] == gid].set_index("sample").reindex(ordered_samples)["zscore"].to_numpy(dtype=float)
            mat[i] = np.nan_to_num(vals, nan=0.0)
        row_labels = [_short_label(str(gname), 22) for _, gname in heat_markers]
        fig = _draw_marker_heatmap(plt, mat, ordered_samples, groups, levels, row_labels,
                                   f"Top {len(heat_markers)} biomarkers - row z-score (n={len(samples)} samples)")
        caption = (
            f"Top 标志物表达热图：展示排名前 {len(heat_markers)} 的标志物在 {len(samples)} 个样本中的行 z 分数表达"
            f"（按分组排列样本，顶部色条为分组）；数值来自 {state['matrix_label']} 表达矩阵并按基因标准化。"
        )
        how_to = ("行是标志物、列是样本（按分组排序）；颜色红表示相对高表达、蓝表示相对低表达；"
                  "同一分组内颜色一致的区域提示标志物具有组间判别性。")
        rec = out.add_figure(plt, fig, "top_markers_heatmap", "ml_top_markers_heatmap",
                             "图：Top 标志物表达热图", caption, how_to, method,
                             {"n_markers": len(heat_markers), "n_samples": len(samples)},
                             ["ml_top_markers", "ml_marker_expression"])
        fig_paths["heatmap"] = rec["png"]

    # 11. marker correlation heatmap
    if not correlation_matrix.empty:
        corr = correlation_matrix.to_numpy(dtype=float)
        labels = [_short_label(str(c), 18) for c in correlation_matrix.columns]
        fig, ax = plt.subplots(figsize=(max(5.2, 0.42 * len(labels) + 2.8),
                                        max(4.6, 0.42 * len(labels) + 2.4)))
        im = ax.imshow(corr, cmap=theme.diverging_cmap(), vmin=-1, vmax=1, interpolation="nearest")
        ax.set_xticks(np.arange(len(labels)))
        ax.set_yticks(np.arange(len(labels)))
        ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=theme.type_scale("note"))
        ax.set_yticklabels(labels, fontsize=theme.type_scale("note"))
        ax.set_title(f"Top biomarker correlation matrix (n={len(samples)} samples)")
        fig.colorbar(im, ax=ax, shrink=0.8, label="Pearson r")
        fig.subplots_adjust(left=0.26, right=0.90, top=0.88, bottom=0.26)
        vals = corr[np.triu_indices_from(corr, k=1)]
        mean_abs = float(np.nanmean(np.abs(vals))) if len(vals) else float("nan")
        caption = (
            f"Top 标志物相关矩阵：{len(labels)} 个标志物跨 {len(samples)} 个样本的 Pearson 相关系数，"
            f"非对角平均 |r|={mean_abs:.3f}；颜色红为正相关、蓝为负相关，对角线恒为 1。"
        )
        how_to = ("每个格子为两个标志物的表达相关系数；强正相关集群可能代表同一通路/共表达模块，"
                  "近零相关提示标志物提供互补信息。")
        rec = out.add_figure(plt, fig, "marker_correlation", "ml_marker_correlation_fig",
                             "图：Top 标志物相关矩阵", caption, how_to, method,
                             {"n_markers": len(labels), "n_samples": len(samples)},
                             ["ml_marker_correlation"])
        fig_paths["correlation"] = rec["png"]

    # 12. score distribution by true group
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    rng = np.random.default_rng(int(seed) + 909)
    offsets = np.linspace(-0.18, 0.18, len(levels)) if len(levels) > 1 else np.array([0.0])
    width = 0.8 / max(1, len(levels)) * 0.75
    positions_base = np.arange(len(model_order))
    for li, lev in enumerate(levels):
        color = _group_colors(levels)[lev]
        for mi, key in enumerate(model_order):
            p = oof_proba[key][:, pos_idx]
            vals = p[y_idx == classes.index(lev)]
            pos = mi + offsets[li]
            bp = ax.boxplot([vals] if len(vals) else [np.array([0.0])], positions=[pos],
                            widths=width, patch_artist=True, showfliers=False,
                            medianprops={"color": theme.color("ink"), "linewidth": 0.9})
            for patch in bp["boxes"]:
                patch.set_facecolor(color)
                patch.set_alpha(0.35)
                patch.set_edgecolor(theme.color("spine"))
            if len(vals):
                ax.scatter(pos + rng.uniform(-width * 0.25, width * 0.25, size=len(vals)), vals,
                           s=9, color=color, alpha=0.85, edgecolors="white", linewidths=0.3, zorder=3)
    ax.set_xticks(positions_base)
    tick_labels = [model_df.loc[model_df["model"] == k, "model_label"].iloc[0] for k in model_order]
    ax.set_xticklabels([_short_label(lbl, 18) for lbl in tick_labels],
                       rotation=25, ha="right", fontsize=theme.type_scale("note"))
    ax.set_ylabel(f"OOF probability ({state['pos_label']})")
    ax.set_title("Out-of-fold score distribution by true group")
    from matplotlib.patches import Patch

    handles = [Patch(facecolor=_group_colors(levels)[lev], alpha=0.5, label=str(lev)) for lev in levels]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False,
              fontsize=theme.type_scale("legend"))
    ax.grid(True, axis="y", alpha=0.3, linewidth=theme.line_width("grid"))
    fig.subplots_adjust(left=0.12, right=0.78, top=0.90, bottom=0.24)
    caption = (
        f"OOF 预测概率分布图：按真实分组（{len(levels)} 组）展示 {len(model_order)} 个模型对正类"
        f"{state['pos_label']} 的预测概率分布（n={len(samples)}）；两组分布分离越明显说明判别能力越强，"
        f"最优模型 AUC={best_auc:.3f}。"
    )
    how_to = ("横轴为模型（每个模型并列展示各真实分组），纵轴为模型预测的正类概率；"
              "箱线图为四分位数与中位数，点为单个样本；正负组分布重叠越多说明误分类风险越高。")
    rec = out.add_figure(plt, fig, "score_distribution", "ml_score_distribution_fig",
                         "图：OOF 评分分布图", caption, how_to, method,
                         {"positive_class": state["pos_label"], "n_models": len(model_order)},
                         ["ml_oof_predictions", "ml_model_comparison"])
    fig_paths["score"] = rec["png"]
    return fig_paths


def pos_label_safe(state: dict[str, Any]) -> str:
    return str(state.get("pos_label", "positive"))


# --------------------------------------------------------------------------- entry point
def _write_manifest(package: Path, manifest: dict[str, Any]) -> None:
    base_dir = Path(package) / BASE_REL
    base_dir.mkdir(parents=True, exist_ok=True)
    (base_dir / "manifest.json").write_text(
        json.dumps(_jsonable(manifest), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def run_ml_biomarkers(package: Path, ctx: dict[str, Any]) -> dict[str, Any]:
    """Train ML biomarker models on ``ctx['vst']`` and write figures/tables under 9.Advanced/ml_biomarkers."""
    package = Path(package)
    expr, matrix_label = _expression_input(ctx)
    if expr.empty or expr.shape[1] == 0 or expr.shape[0] == 0:
        return _empty("ctx 中缺少可用的 vst/normalised 表达矩阵，跳过机器学习标志物分析。")
    samples = list(expr.columns)
    if len(samples) < MIN_SAMPLES:
        return _empty(f"样本数 {len(samples)} < {MIN_SAMPLES}，样本不足，跳过机器学习标志物分析。")

    groups, group_name = _resolve_groups(ctx, samples)
    if groups is None:
        return _empty("未找到可用分组信息（至少需要 2 个分组），跳过机器学习标志物分析。")
    valid = groups.notna() & ~groups.astype(str).str.strip().isin(["", "nan", "None", "NA"])
    keep_samples = [s for s in samples if bool(valid.get(s, False))]
    if len(keep_samples) < MIN_SAMPLES:
        return _empty(f"有分组标签的样本数 {len(keep_samples)} < {MIN_SAMPLES}，跳过机器学习标志物分析。")
    expr = expr.loc[:, keep_samples]
    samples = keep_samples
    groups = groups.reindex(samples).astype(str)
    classes = sorted(set(groups.tolist()))
    if len(classes) < 2:
        return _empty(f"仅有一个分组（{classes[0] if classes else 'NA'}），无法训练二分类/多分类模型，跳过。")

    variances_all = expr.var(axis=1, ddof=1).fillna(0.0)
    keep_genes = variances_all > 0
    if int(keep_genes.sum()) == 0:
        return _empty("表达矩阵中没有跨样本变异的基因，跳过机器学习标志物分析。")
    expr = expr.loc[keep_genes]
    gene_ids = [str(g) for g in expr.index]
    gene_names = _gene_name_map(ctx, gene_ids)
    E = expr.to_numpy(dtype=float)
    n_samples = len(samples)
    n_classes = len(classes)
    y = groups.to_numpy(dtype=object)
    y_idx = np.array([classes.index(str(v)) for v in y], dtype=int)
    seed = int(ctx.get("seed", 123) or 123)

    contrasts = [c for c in (ctx.get("contrasts") or []) if isinstance(c, dict)]
    ref_label, tgt_label = None, None
    if contrasts:
        first = contrasts[0]
        ref_c = str(first.get("reference")) if first.get("reference") is not None else None
        tgt_c = str(first.get("target")) if first.get("target") is not None else None
        if ref_c in classes and tgt_c in classes and ref_c != tgt_c:
            ref_label, tgt_label = ref_c, tgt_c
    if tgt_label is None:
        tgt_label = classes[-1]
    if ref_label is None:
        ref_label = classes[0] if len(classes) > 1 else classes[0]
    if tgt_label == ref_label:
        tgt_label = classes[-1]
        ref_label = classes[0]
    pos_idx = classes.index(tgt_label)

    small_sample = n_samples <= 20
    max_features = _max_features(n_samples)
    n_folds, n_repeats = _cv_spec(n_samples)
    cv_scheme = ("LOOCV" if n_folds >= n_samples else f"repeated stratified {n_folds}-fold CV")
    folds = _assign_folds(y, n_folds, n_repeats, seed)

    # Full-data gene-level statistics (descriptive screening + candidate table)
    f_all = _anova_f(E, y_idx, n_classes)
    df_b = max(1, n_classes - 1)
    df_w = max(1, n_samples - n_classes)
    from scipy import stats as _scipy_stats

    with np.errstate(divide="ignore", invalid="ignore"):
        p_all = _scipy_stats.f.sf(f_all, df_b, df_w)
    p_all = np.asarray(p_all, dtype=float)
    p_all[~np.isfinite(p_all)] = 1.0
    p_all[f_all <= 0] = 1.0
    padj_all = _bh_adjust(p_all)
    pool_k = int(min(len(gene_ids), max(max_features, 20) if small_sample else max(max_features + 20, 40), 80))
    pool_order = np.lexsort((np.asarray(gene_ids), -f_all))[:pool_k]
    pool_gene_ids = [gene_ids[i] for i in pool_order]
    E_pool = E[pool_order]
    pool_set = set(pool_gene_ids)

    # ---- cross-validation (feature selection strictly inside outer folds)
    cv = _cross_validate(E, gene_ids, y, classes, folds, max_features, seed, pos_idx=pos_idx)
    oof_proba: dict[str, np.ndarray] = cv["oof_proba"]
    fold_rows = cv["folds"]
    selected_gene_folds: dict[str, set[tuple[int, int]]] = {}
    for row in cv["features"]:
        gid = str(row["gene_id"])
        selected_gene_folds.setdefault(gid, set()).add((int(row["repeat"]), int(row["fold"])))
    n_outer = max(1, len(fold_rows))

    # ---- full-data models / elastic-net path / stability selection on the fixed pool
    full = _full_feature_models(E_pool, y_idx, n_classes, seed)
    path_rows = _elastic_net_path(E_pool, y_idx, n_classes, seed)
    stab = _stability_selection(E_pool, y_idx, n_classes, seed)

    # ---- tables
    base_dir = package / BASE_REL
    if base_dir.exists():
        shutil.rmtree(base_dir)
    out = _Output(package)

    # candidate feature table (top descriptive candidates across all genes)
    top_candidate_n = int(min(len(gene_ids), max(100, max_features * 3)))
    cand_order = np.lexsort((np.asarray(gene_ids), -f_all))[:top_candidate_n]
    lfc_map = _differential_log2fc(ctx)
    candidate_rows = []
    for rank_i, gi in enumerate(cand_order, 1):
        gid = gene_ids[gi]
        candidate_rows.append({
            "rank": rank_i, "gene_id": gid, "gene_name": str(gene_names.get(gid, gid)),
            "variance": float(variances_all.get(gid, 0.0)),
            "univariate_f": float(f_all[gi]), "univariate_p": float(p_all[gi]),
            "univariate_padj": float(padj_all[gi]),
            "differential_abs_log2fc": float(abs(lfc_map[gid])) if gid in lfc_map.index else float("nan"),
            "in_pool": bool(gid in pool_set),
            "selected_outer_folds": int(len(selected_gene_folds.get(gid, set()))),
        })
    candidate_df = pd.DataFrame(candidate_rows)
    out.add_table(candidate_df, "candidate_features", "ml_candidate_features", "候选特征筛选表",
                  f"按全数据单变量 ANOVA F 排序的前 {len(candidate_df)} 个候选基因（共 {len(gene_ids)} 个变异基因）；"
                  f"列含方差、单变量 F/p/BH q、差异 log2FC 绝对值及外层折叠入选次数；仅用于描述，CV 内特征选择在折内重做。")

    # CV folds table
    fold_table_rows = []
    for fold_info in folds:
        for test_i in fold_info["test"]:
            fold_table_rows.append({
                "sample": samples[int(test_i)], "group": str(groups.iloc[int(test_i)]),
                "repeat": int(fold_info["repeat"]), "fold": int(fold_info["fold"]),
                "role": "test",
            })
    fold_table = pd.DataFrame(fold_table_rows)
    out.add_table(fold_table, "cv_folds", "ml_cv_folds", "交叉验证折分配表",
                  f"{len(samples)} 个样本 × {n_repeats} 次重复的 {cv_scheme} 折分配（共 {len(fold_table)} 行）；"
                  f"每行记录样本在某次重复中作为测试集的折编号，固定 seed={seed} 生成。")

    # selected features per outer fold
    selected_rows = []
    for row in cv["features"]:
        gid = str(row["gene_id"])
        selected_rows.append({
            "repeat": int(row["repeat"]), "fold": int(row["fold"]), "rank": int(row["rank"]),
            "gene_id": gid, "gene_name": str(gene_names.get(gid, gid)),
            "univariate_f": float(row["univariate_f"]),
        })
    selected_df = pd.DataFrame(selected_rows, columns=["repeat", "fold", "rank", "gene_id",
                                                       "gene_name", "univariate_f"])
    out.add_table(selected_df, "cv_selected_features", "ml_cv_selected_features", "外层折内选择特征表",
                  f"每个外层训练折内按单变量 ANOVA F 选出的前 {max_features} 个特征（共 {len(selected_df)} 行）；"
                  f"测试集不参与特征选择，避免选择性泄漏。")

    # model comparison table
    y_bin = (y_idx == pos_idx).astype(int)
    repeat_metrics_df = pd.DataFrame(cv["repeat_metrics"])
    model_rows = []
    for key in MODEL_KEYS:
        proba = oof_proba[key]
        metrics = _binary_or_macro_metrics(y_idx, proba, n_classes, pos_idx=pos_idx)
        if n_classes == 2:
            auc_lo, auc_hi = _bootstrap_auc_ci(y_bin, proba[:, pos_idx], n_classes, seed)
        else:
            auc_lo, auc_hi = float("nan"), float("nan")
        sub_rep = repeat_metrics_df[repeat_metrics_df["model"] == key] if not repeat_metrics_df.empty else pd.DataFrame()
        model_rows.append({
            "model": key, "model_label": MODEL_LABELS[key],
            "auc": metrics["auc"], "auc_ci_low": auc_lo, "auc_ci_high": auc_hi,
            "pr_auc": metrics["pr_auc"], "accuracy": metrics["accuracy"],
            "sensitivity": metrics["sensitivity"], "specificity": metrics["specificity"],
            "f1": metrics["f1"], "brier": metrics["brier"],
            "repeat_auc_mean": float(sub_rep["auc"].mean()) if len(sub_rep) else float("nan"),
            "repeat_auc_sd": float(sub_rep["auc"].std(ddof=1)) if len(sub_rep) > 1 else float("nan"),
            "repeat_pr_mean": float(sub_rep["pr_auc"].mean()) if len(sub_rep) else float("nan"),
            "n_samples": int(n_samples), "n_splits": int(len(folds)),
            "n_repeats": int(n_repeats), "n_folds": int(n_folds),
            "n_features_max": int(max_features),
        })
    model_df = pd.DataFrame(model_rows)
    model_df["_sort_auc"] = model_df["auc"].map(lambda v: -float(v) if math.isfinite(float(v)) else float("inf"))
    model_df = model_df.sort_values(["_sort_auc", "model"], kind="mergesort").drop(columns=["_sort_auc"])
    model_df.insert(0, "rank", np.arange(1, len(model_df) + 1))
    model_df["is_best"] = model_df["rank"] == 1
    model_df = model_df.reset_index(drop=True)
    best_model = str(model_df.iloc[0]["model"])
    best_auc = float(model_df.iloc[0]["auc"])
    best_pr = float(model_df.iloc[0]["pr_auc"])
    out.add_table(model_df, "model_comparison", "ml_model_comparison", "模型性能对比表",
                  f"{len(model_df)} 个模型的 OOF 性能汇总（{len(samples)} 个样本，{cv_scheme}，"
                  f"折内最多 {max_features} 个特征）：AUC 及 bootstrap 95% CI、PR-AUC、准确率、敏感度、"
                  f"特异度、F1、Brier 与重复间 AUC 均值/标准差；最优模型 {MODEL_LABELS[best_model]}（AUC={best_auc:.3f}）。")

    # repeat-level metrics table
    if repeat_metrics_df.empty:
        repeat_metrics_df = pd.DataFrame(columns=["repeat", "model", "auc", "pr_auc", "accuracy",
                                                  "sensitivity", "specificity", "f1", "brier"])
    else:
        repeat_metrics_df = repeat_metrics_df.copy()
        repeat_metrics_df["model_label"] = repeat_metrics_df["model"].map(MODEL_LABELS)
        repeat_metrics_df = repeat_metrics_df[["repeat", "model", "model_label", "auc", "pr_auc",
                                               "accuracy", "sensitivity", "specificity", "f1", "brier"]]
    out.add_table(repeat_metrics_df, "cv_repeat_metrics", "ml_cv_repeat_metrics", "重复交叉验证分层指标表",
                  f"每次重复的 OOF 指标（共 {len(repeat_metrics_df)} 行，{n_repeats} 次重复 × {len(MODEL_KEYS)} 个模型）；"
                  f"用于观察重复间稳定性。")

    # OOF predictions table
    oof_rows = []
    for i, sample in enumerate(samples):
        row: dict[str, Any] = {"sample": sample, "group": str(groups.iloc[i]),
                               "true_label": str(y[i]), "true_index": int(y_idx[i])}
        for key in MODEL_KEYS:
            proba = oof_proba[key]
            if n_classes == 2:
                p_pos = float(proba[i, pos_idx])
                row[f"prob_{key}"] = p_pos
                row[f"pred_{key}"] = tgt_label if p_pos >= 0.5 else ref_label
            else:
                for ci, cls in enumerate(classes):
                    row[f"prob_{key}_{cls}"] = float(proba[i, ci])
                row[f"pred_{key}"] = classes[int(proba[i].argmax())]
        oof_rows.append(row)
    oof_df = pd.DataFrame(oof_rows)
    out.add_table(oof_df, "oof_predictions", "ml_oof_predictions", "样本 OOF 预测表",
                  f"每个样本的 OOF 预测结果（{len(oof_df)} 行）：真实分组、正类 {tgt_label} 的预测概率"
                  f"（多类时含各类别概率）与预测类别；OOF 概率为各次重复的平均。")

    # ROC / PR curve data
    roc_rows, pr_rows = [], []
    for key in MODEL_KEYS:
        rr, pp = _roc_pr_curves(y_idx, oof_proba[key], n_classes, classes, pos_idx=pos_idx)
        for r in rr:
            roc_rows.append({"model": key, "model_label": MODEL_LABELS[key], **r})
        for p in pp:
            pr_rows.append({"model": key, "model_label": MODEL_LABELS[key], **p})
    roc_df = pd.DataFrame(roc_rows, columns=["model", "model_label", "class", "fpr", "tpr", "threshold"])
    pr_df = pd.DataFrame(pr_rows, columns=["model", "model_label", "class", "recall", "precision"])
    out.add_table(roc_df, "roc_data", "ml_roc_data", "ROC 曲线数据表",
                  f"各模型 OOF ROC 曲线的 FPR/TPR/阈值数据（共 {len(roc_df)} 行；二分类为正类 {tgt_label}，"
                  f"多分类为 one-vs-rest 各类别曲线）。")
    out.add_table(pr_df, "pr_data", "ml_pr_data", "PR 曲线数据表",
                  f"各模型 OOF 精确率-召回率曲线数据（共 {len(pr_df)} 行）；与 ROC 数据对应。")

    # confusion matrix table (all models)
    from sklearn.metrics import confusion_matrix

    conf_rows = []
    for key in MODEL_KEYS:
        proba = oof_proba[key]
        if n_classes == 2:
            pred = np.where(proba[:, pos_idx] >= 0.5, pos_idx, 1 - pos_idx)
        else:
            pred = proba.argmax(axis=1)
        cm = confusion_matrix(y_idx, pred, labels=np.arange(n_classes))
        for ti in range(n_classes):
            row_sum = int(cm[ti].sum())
            for pi in range(n_classes):
                conf_rows.append({
                    "model": key, "model_label": MODEL_LABELS[key],
                    "true_label": classes[ti], "predicted_label": classes[pi],
                    "count": int(cm[ti, pi]),
                    "row_fraction": float(cm[ti, pi] / row_sum) if row_sum else float("nan"),
                })
    conf_df = pd.DataFrame(conf_rows)
    out.add_table(conf_df, "confusion_matrix", "ml_confusion_matrix", "混淆矩阵表",
                  f"全部 {len(MODEL_KEYS)} 个模型的 OOF 混淆矩阵逐格计数（共 {len(conf_df)} 行，"
                  f"{n_classes} 类）；row_fraction 为该真实类别内的比例。")

    # feature importance / stability table
    pool_f = f_all[pool_order]
    pool_p = p_all[pool_order]
    pool_padj = padj_all[pool_order]
    mean_pos = E_pool[:, y_idx == pos_idx].mean(axis=1)
    neg_mask = y_idx != pos_idx
    mean_neg = E_pool[:, neg_mask].mean(axis=1) if neg_mask.any() else np.full(pool_k, np.nan)
    imp_rows = []
    for pi, gi in enumerate(pool_order):
        gid = pool_gene_ids[pi]
        mean_coef = float(stab["mean_coef"][pi])
        direction = "positive" if mean_coef > 1e-8 else ("negative" if mean_coef < -1e-8 else "unstable")
        imp_rows.append({
            "rank": pi + 1, "gene_id": gid, "gene_name": str(gene_names.get(gid, gid)),
            "variance": float(variances_all.get(gid, 0.0)),
            "univariate_f": float(pool_f[pi]), "univariate_p": float(pool_p[pi]),
            "univariate_padj": float(pool_padj[pi]),
            "selected_outer_folds": int(len(selected_gene_folds.get(gid, set()))),
            "selected_fold_fraction": float(len(selected_gene_folds.get(gid, set())) / n_outer),
            "l2_coefficient": float(full["l2_coef"][pi]),
            "enet_coefficient": float(full["enet_coef"][pi]),
            "rf_importance": float(full["rf_importance"][pi]),
            "stability_frequency": float(stab["frequency"][pi]),
            "mean_bootstrap_coefficient": mean_coef,
            "bootstrap_coefficient_sd": float(stab["sd_coef"][pi]),
            "direction": direction,
            "group_mean_positive": float(mean_pos[pi]),
            "group_mean_negative": float(mean_neg[pi]),
            "group_mean_difference": float(mean_pos[pi] - mean_neg[pi]),
        })
    importance_df = pd.DataFrame(imp_rows)
    out.add_table(importance_df, "feature_importance", "ml_feature_importance", "特征重要性与稳定性选择表",
                  f"候选池 {pool_k} 个基因的全数据单变量统计、标准化 L2/弹性网系数、随机森林重要性、"
                  f"{BOOTSTRAP_B} 次 bootstrap 弹性网入选频率与系数方向（共 {len(importance_df)} 行）；"
                  f"高频且方向一致的特征更稳健。")

    # top markers table
    top_df = importance_df.head(min(TOP_MARKERS_N, len(importance_df))).copy()
    top_df.insert(0, "marker_rank", np.arange(1, len(top_df) + 1))
    out.add_table(top_df, "top_markers", "ml_top_markers", "Top 标志物汇总表",
                  f"排名前 {len(top_df)} 的标志物（按单变量 F 排序）：含方向、稳定性频率、弹性网/L2 系数、"
                  f"随机森林重要性及正/负组均值差；首位 {top_df.iloc[0]['gene_name']}"
                  f"（{top_df.iloc[0]['gene_id']}，F={float(top_df.iloc[0]['univariate_f']):.2f}）。")

    # marker expression long table (top display markers)
    heat_markers = top_df.head(min(12, len(top_df)))[["gene_id", "gene_name"]].values.tolist()
    # unique display labels for correlation matrix
    label_counts: dict[str, int] = {}
    for _, gname in heat_markers:
        label_counts[str(gname)] = label_counts.get(str(gname), 0) + 1
    display_labels = []
    for gid, gname in heat_markers:
        disp = str(gname) if label_counts[str(gname)] == 1 else f"{gname} ({gid})"
        display_labels.append(disp)
    expr_rows = []
    corr_data: dict[str, pd.Series] = {}
    for (gid, gname), disp in zip(heat_markers, display_labels):
        pi = pool_gene_ids.index(gid)
        vals = E_pool[pi, :].astype(float)
        mean_v = float(np.mean(vals))
        sd_v = float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0
        if not math.isfinite(sd_v) or sd_v <= 0:
            sd_v = 1.0
        corr_data[disp] = pd.Series(vals, index=samples)
        for si, sample in enumerate(samples):
            expr_rows.append({
                "sample": sample, "group": str(groups.iloc[si]),
                "gene_id": gid, "gene_name": str(gname),
                "expression": float(vals[si]),
                "zscore": float((vals[si] - mean_v) / sd_v),
            })
    expr_df = pd.DataFrame(expr_rows, columns=["sample", "group", "gene_id", "gene_name",
                                               "expression", "zscore"])
    out.add_table(expr_df, "marker_expression", "ml_marker_expression", "Top 标志物逐样本表达表",
                  f"前 {len(heat_markers)} 个标志物在 {len(samples)} 个样本中的原始表达与行 z 分数"
                  f"（共 {len(expr_df)} 行）；用于箱线图与热图展示。")
    if corr_data:
        corr_df = pd.DataFrame(corr_data).corr(method="pearson")
        corr_out = corr_df.copy()
        corr_out.index.name = "marker"
        corr_out = corr_out.reset_index()
    else:
        corr_df = pd.DataFrame()
        corr_out = pd.DataFrame(columns=["marker"])
    out.add_table(corr_out, "marker_correlation", "ml_marker_correlation", "Top 标志物相关矩阵表",
                  f"{len(display_labels)} 个 Top 标志物跨 {len(samples)} 个样本的 Pearson 相关矩阵"
                  f"（{max(1, len(corr_out))} 行）；对角线为 1。")

    # elastic-net path table
    path_df = pd.DataFrame(path_rows, columns=["alpha", "feature_index", "coefficient",
                                               "abs_coefficient", "selected"])
    if not path_df.empty:
        path_df["gene_id"] = path_df["feature_index"].map(
            lambda idx: pool_gene_ids[int(idx)] if 0 <= int(idx) < len(pool_gene_ids) else str(idx))
        path_df["gene_name"] = path_df["gene_id"].map(lambda g: str(gene_names.get(str(g), g)))
        path_df = path_df[["alpha", "feature_index", "gene_id", "gene_name", "coefficient",
                           "abs_coefficient", "selected"]]
    out.add_table(path_df, "enet_path", "ml_enet_path", "弹性网系数路径表",
                  f"弹性网逻辑回归（l1_ratio=0.5）在 {int(path_df['alpha'].nunique()) if not path_df.empty else 0} 个 "
                  f"alpha 取值下的特征系数路径（共 {len(path_df)} 行，候选池 {pool_k} 个基因）；"
                  f"selected 标记非零系数。")

    # calibration + decision curve tables
    calib_rows = []
    for key in MODEL_KEYS:
        p = oof_proba[key][:, pos_idx]
        for row in _calibration_table(y_bin, p, n_bins=3):
            calib_rows.append({"model": key, "model_label": MODEL_LABELS[key], **row})
    calib_df = pd.DataFrame(calib_rows, columns=["model", "model_label", "bin", "n",
                                                  "mean_predicted", "observed_rate",
                                                  "min_predicted", "max_predicted"])
    out.add_table(calib_df, "calibration", "ml_calibration", "校准数据表",
                  f"各模型 OOF 预测概率按分位数分箱（至多 3 箱）的平均预测概率与观测阳性比例"
                  f"（共 {len(calib_df)} 行，正类 {tgt_label}）。")

    dec_rows = []
    for row in _decision_curve(y_bin, oof_proba[best_model][:, pos_idx]):
        dec_rows.append({"model": best_model, **row})
    dec_df = pd.DataFrame(dec_rows, columns=["model", "threshold", "net_benefit_model",
                                             "net_benefit_treat_all", "net_benefit_treat_none"])
    out.add_table(dec_df, "decision_curve", "ml_decision_curve", "决策曲线数据表",
                  f"最优模型 {MODEL_LABELS[best_model]} 在 0.01-0.99 阈值下的净获益及全治疗/不治疗基线"
                  f"（共 {len(dec_df)} 行）；仅探索性参考。")

    # settings table
    settings_rows = [
        ("seed", str(seed)), ("expression_matrix", matrix_label),
        ("n_samples", str(n_samples)), ("n_input_genes", str(int(expr.shape[0]))),
        ("n_classes", str(n_classes)), ("classes", ";".join(classes)),
        ("positive_class", tgt_label), ("reference_class", ref_label),
        ("cv_scheme", cv_scheme), ("n_folds", str(int(n_folds))),
        ("n_repeats", str(int(n_repeats))), ("n_splits", str(int(len(folds)))),
        ("max_features_per_fold", str(int(max_features))),
        ("feature_selection", "in-fold one-way ANOVA F screening (no leakage)"),
        ("candidate_pool_features", str(int(pool_k))),
        ("stability_bootstrap", str(int(BOOTSTRAP_B))),
        ("rf_trees", str(int(RF_TREES))),
        ("small_sample", str(bool(small_sample)).lower()),
        ("clinical_use", "not_for_clinical_use"),
    ]
    settings_df = pd.DataFrame(settings_rows, columns=["parameter", "value"])
    out.add_table(settings_df, "settings", "ml_settings", "分析参数表",
                  f"机器学习标志物模块的固定参数（共 {len(settings_df)} 行）：seed={seed}、{cv_scheme}、"
                  f"折内最多 {max_features} 个特征、bootstrap {BOOTSTRAP_B} 次、随机森林 {RF_TREES} 棵树。")

    # ---- figures
    method = (
        "交叉验证外层折内单变量 ANOVA F 特征筛选 + 标准化后训练 L2 逻辑回归/弹性网逻辑回归/"
        "线性与 RBF 支持向量机/随机森林；OOF 预测概率跨重复平均后计算 AUC、PR-AUC、准确率、敏感度、"
        "特异度、F1 与 Brier 分数，AUC 置信区间用固定种子 bootstrap 百分位法；稳定性选择为分层 "
        "bootstrap 弹性网入选频率与系数方向；全数据重要性用于描述且可能乐观偏倚。"
    )
    state = {
        "samples": samples, "groups": groups, "levels": sorted(set(groups.tolist())),
        "classes": classes, "y_idx": y_idx, "pos_idx": pos_idx,
        "pos_label": tgt_label, "neg_label": ref_label,
        "oof_proba": oof_proba, "model_df": model_df, "best_model": best_model,
        "importance_table": importance_df, "top_markers": top_df,
        "expression_table": expr_df, "correlation_matrix": corr_df,
        "enet_path": path_df, "calibration": calib_df, "decision": dec_df,
        "pool_gene_ids": pool_gene_ids, "gene_names": gene_names, "seed": seed,
        "matrix_label": matrix_label,
    }
    with _plate() as plt:
        fig_paths = _build_figures(plt, out, state, method)

    # ---- summary
    n_fig = len(out.figures)
    n_tab = len(out.tables)
    top1 = top_df.iloc[0]
    clinical_caveat = "探索性分析，AUC 存在乐观偏倚风险，不能作为临床检测。"
    if small_sample:
        clinical_caveat = "探索性、小样本、AUC 乐观偏倚风险，不能作为临床检测。"
    else:
        clinical_caveat = "探索性分析，AUC 可能乐观偏倚，不能作为临床检测。"
    headline = (
        f"机器学习标志物：{MODEL_LABELS[best_model]} OOF AUC={best_auc:.3f}（n={n_samples}，"
        f"{len(classes)} 类），首要标志物 {top1['gene_name']}"
    )
    detail = (
        f"在 {n_samples} 个样本、{len(expr)} 个变异基因上以 {cv_scheme}（{n_repeats} 次重复，"
        f"每折最多 {max_features} 个特征）评估 {len(MODEL_KEYS)} 个模型；最优 {MODEL_LABELS[best_model]} "
        f"OOF AUC={best_auc:.3f}（95% CI {float(model_df.iloc[0]['auc_ci_low']):.3f}-"
        f"{float(model_df.iloc[0]['auc_ci_high']):.3f}），PR-AUC={best_pr:.3f}，"
        f"准确率={float(model_df.iloc[0]['accuracy']):.3f}；首要标志物 {top1['gene_name']}"
        f"（{top1['gene_id']}，稳定性频率={float(top1['stability_frequency']):.3f}，"
        f"方向={top1['direction']}）；共 {n_fig} 张图、{n_tab} 张表（9.Advanced/ml_biomarkers/）。"
        f"{clinical_caveat}"
    )
    summary = {
        "status": "ok",
        "headline": headline, "detail": detail, "note": detail,
        "value": _jsonable(best_auc), "figure": fig_paths.get("roc", fig_paths.get("comparison", "")),
        "n_figures": n_fig, "n_tables": n_tab,
        "n_samples": int(n_samples), "n_classes": int(n_classes),
        "n_input_genes": int(expr.shape[0]), "n_features_max": int(max_features),
        "n_pool_features": int(pool_k), "n_split_folds": int(len(folds)),
        "cv_scheme": cv_scheme, "n_folds": int(n_folds), "n_repeats": int(n_repeats),
        "positive_class": tgt_label, "reference_class": ref_label,
        "best_model": best_model, "best_model_label": MODEL_LABELS[best_model],
        "best_auc": _jsonable(best_auc), "best_pr_auc": _jsonable(best_pr),
        "small_sample": bool(small_sample), "small_sample_warning": bool(small_sample),
        "clinical_caveat": clinical_caveat, "clinical_use": "not_for_clinical_use",
        "method": method,
        "warnings": ([clinical_caveat] if small_sample else []),
    }
    manifest = {
        "schema": "omicsflow.ml_biomarkers/1", "family": FAMILY,
        "n_figures": n_fig, "n_tables": n_tab,
        "figures": out.figures, "tables": out.tables, "summary": summary,
        "params": {k: v for k, v in settings_rows},
        "warnings": summary["warnings"],
    }
    _write_manifest(package, manifest)
    return {"family": FAMILY, "figures": out.figures, "tables": out.tables,
            "summary": _jsonable(summary), "skipped": False, "status": "ok"}
