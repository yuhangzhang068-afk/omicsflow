"""Sample-level QC computed from a count matrix (OP 2.2).

The thresholds in :data:`THRESHOLDS` and the rules below are pre-registered in
``docs/QC_RULES.md``: they are fixed before looking at any dataset and must not be tuned per
project. The function reads a gene x sample count matrix and an observations table
(``sample``, group column, optional covariates), and returns a plain dict that is written to
``qc.json`` in the inputs directory and copied into ``1.QC/`` of the delivery package.

Checks (all computed from the counts only; no BAM/FASTQ needed):

* ``library_size`` - total counts per sample (only assessed when the matrix has at least
  :data:`FULL_MATRIX_MIN_GENES` genes; on a subset matrix the number says nothing about
  sequencing depth, so it is reported but not judged);
* ``detected_genes`` - genes with count >= 10, as a fraction of all genes in the matrix;
* ``complexity`` - share of counts in the top 100 genes (full matrices only);
* ``sample_correlation`` - minimum pairwise Spearman correlation of log2(CPM+1) within a
  group;
* ``pca_outlier`` - distance to own-group centroid in PCA space > 3 x median distance;
* ``sample_swap`` - a sample correlates on average more with another group than with its own;
* ``sex_markers`` - female (Xist) vs male (Y-linked) marker expression, compared with a
  declared ``sex`` column when the observations table has one;
* ``covariate_pc1`` - fraction of PC1 variance explained by a covariate (eta squared), warned
  when a covariate explains more of PC1 than the group does.

Status: ``fail`` (any failing check -> ``recommend_delivery = False``, "不建议交付"),
``warn`` (only warnings -> deliverable but flagged) or ``pass``.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from .errors import OmicsFlowError, Severity

QC_SCHEMA = "omicsflow.qc/1"

# Pre-registered thresholds - see docs/QC_RULES.md. Do not tune per dataset.
THRESHOLDS = {
    "full_matrix_min_genes": 5000,
    "min_library_size": 1_000_000,
    "warn_library_size": 5_000_000,
    "detected_count": 10,
    "min_detected_fraction": 0.20,
    "warn_detected_fraction": 0.40,
    # A matrix quantified against a full annotation (GENCODE: ~77k mouse genes incl. lncRNA and pseudogenes)
    # makes the fraction small for healthy libraries; the fraction rules apply only below these absolute counts.
    "min_detected_genes": 10_000,
    "warn_detected_genes": 12_000,
    "max_top100_share": 0.50,
    "warn_top100_share": 0.35,
    "min_within_group_spearman": 0.70,
    "warn_within_group_spearman": 0.85,
    "swap_margin": 0.10,
    "pca_top_genes": 500,
    "pca_outlier_factor": 3.0,
    "covariate_eta2_warn": 0.50,
}
FULL_MATRIX_MIN_GENES = THRESHOLDS["full_matrix_min_genes"]

SEX_MARKERS = {
    "mouse": {"female": ("Xist", "Tsix"), "male": ("Ddx3y", "Eif2s3y", "Uty", "Kdm5d")},
    "human": {"female": ("XIST", "TSIX"), "male": ("DDX3Y", "EIF1AY", "UTY", "KDM5D", "RPS4Y1")},
}


class QCError(OmicsFlowError, RuntimeError):
    """Raised when the QC report cannot be computed at all (e.g. unreadable inputs)."""

    code = "E_QC"
    severity = Severity.NEEDS_HUMAN
    hint = "确认计数矩阵是基因 x 样本的 TSV（首列 gene_id）、observations.tsv 有 sample 列与分组列"


def _issue(issues: list[dict], code: str, severity: str, check: str, message: str,
           samples: list[str] | None = None) -> None:
    issues.append({"code": code, "severity": severity, "check": check,
                   "message": message, "samples": samples or []})


def _r(x: float, digits: int = 4) -> float:
    return float(round(float(x), digits)) if x == x else float("nan")


def _normalise_sex(value: str) -> str | None:
    key = str(value).strip().lower()
    if key in {"f", "female", "女", "雌"}:
        return "female"
    if key in {"m", "male", "男", "雄"}:
        return "male"
    return None


def _eta_squared(pc: np.ndarray, labels: list[str]) -> float:
    total = float(np.sum((pc - pc.mean()) ** 2))
    if total <= 0 or len(set(labels)) < 2:
        return 0.0
    frame = pd.DataFrame({"pc": pc, "g": labels})
    means = frame.groupby("g")["pc"].transform("mean")
    between = float(np.sum((means - pc.mean()) ** 2))
    return between / total


def run_qc(counts_path: str | Path, observations_path: str | Path, out_path: str | Path | None = None,
           *, sample_column: str = "sample", group_column: str | None = None,
           species: str | None = None, covariates: list[str] | None = None) -> dict:
    """Compute sample-level QC and (optionally) write it as JSON; returns the dict."""
    from .engine_pydeseq2 import load_counts

    try:
        counts, names = load_counts(counts_path)
        obs = pd.read_csv(observations_path, sep="\t", dtype=str)
    except Exception as exc:
        raise QCError(f"读取 QC 输入失败：{type(exc).__name__}: {exc}") from exc
    if sample_column not in obs.columns:
        raise QCError(f"observations 表缺少样本列 {sample_column!r}（现有列：{', '.join(obs.columns)}）")
    if group_column is None:
        remaining = [c for c in obs.columns if c != sample_column]
        if not remaining:
            raise QCError("observations 表只有样本列，无法确定分组列")
        group_column = remaining[0]
    if group_column not in obs.columns:
        raise QCError(f"observations 表缺少分组列 {group_column!r}")

    samples = [str(s) for s in obs[sample_column]]
    missing = [s for s in samples if s not in counts.columns]
    if missing:
        raise QCError(f"计数矩阵缺少样本列：{', '.join(missing)}")
    mat = counts[samples].apply(pd.to_numeric, errors="coerce").fillna(0.0).astype(float)
    n_genes, n_samples = mat.shape
    full_matrix = n_genes >= FULL_MATRIX_MIN_GENES
    groups = [str(g) for g in obs[group_column]]

    library_size = mat.sum(axis=0).to_numpy(dtype=float)
    detected = (mat >= THRESHOLDS["detected_count"]).sum(axis=0).to_numpy(dtype=int)
    detected_fraction = detected / max(n_genes, 1)
    top100 = np.zeros(n_samples)
    for j in range(n_samples):
        column = mat.iloc[:, j].to_numpy()
        total = column.sum()
        if total > 0:
            k = min(100, len(column))
            top100[j] = np.sort(column)[::-1][:k].sum() / total

    with np.errstate(divide="ignore", invalid="ignore"):
        cpm = mat.div(np.where(library_size > 0, library_size, np.nan), axis=1) * 1e6
    logcpm = np.log2(cpm + 1).fillna(0.0)

    # correlation ----------------------------------------------------------
    corr = logcpm.corr(method="spearman")
    own_mean: list[float] = []
    group_min: dict[str, float | None] = {}
    for group in sorted(set(groups)):
        idx = [i for i, g in enumerate(groups) if g == group]
        if len(idx) >= 2:
            values = [float(corr.iloc[a, b]) for k, a in enumerate(idx) for b in idx[k + 1:]]
            group_min[group] = _r(min(values))
        else:
            group_min[group] = None
    for i in range(n_samples):
        others = [j for j in range(n_samples) if j != i and groups[j] == groups[i]]
        own_mean.append(float(np.mean([corr.iloc[i, j] for j in others])) if others else float("nan"))
    within_values = [v for v in group_min.values() if v is not None]
    min_within = min(within_values) if within_values else None

    # swaps -----------------------------------------------------------------
    suspected_swaps: list[str] = []
    if len(set(groups)) >= 2:
        for i in range(n_samples):
            other_groups: dict[str, list[float]] = {}
            for j in range(n_samples):
                if j == i or groups[j] == groups[i]:
                    continue
                other_groups.setdefault(groups[j], []).append(float(corr.iloc[i, j]))
            if not other_groups or np.isnan(own_mean[i]):
                continue
            best_other = max(np.mean(v) for v in other_groups.values())
            if best_other > own_mean[i] + THRESHOLDS["swap_margin"]:
                suspected_swaps.append(samples[i])

    # PCA -------------------------------------------------------------------
    variances = logcpm.var(axis=1)
    varying = variances[variances > 0]
    top_genes = varying.sort_values(ascending=False).index[: THRESHOLDS["pca_top_genes"]]
    pca_info: dict = {"n_genes_used": int(len(top_genes)), "variance_explained": [],
                      "outliers": [], "median_distance": None, "components_used": 0}
    distances = np.zeros(n_samples)
    pc1 = np.zeros(n_samples)
    if n_samples >= 3 and len(top_genes) >= 2:
        x = logcpm.loc[top_genes].T.to_numpy(dtype=float)  # samples x genes
        x = x - x.mean(axis=0, keepdims=True)
        u, s, _ = np.linalg.svd(x, full_matrices=False)
        design = u * s  # samples x components
        explained = (s ** 2) / np.sum(s ** 2)
        cumulative = np.cumsum(explained)
        k = int(np.searchsorted(cumulative, 0.90) + 1)
        k = max(2, min(k, 5, design.shape[1]))
        space = design[:, :k]
        for i in range(n_samples):
            idx = [j for j in range(n_samples) if groups[j] == groups[i] and j != i]
            if idx:
                centroid = space[idx].mean(axis=0)
                distances[i] = float(np.linalg.norm(space[i] - centroid))
        median_distance = float(np.median(distances))
        outlier_idx = [i for i in range(n_samples)
                       if distances[i] > 0 and distances[i] > THRESHOLDS["pca_outlier_factor"] * median_distance]
        pca_info = {"n_genes_used": int(len(top_genes)),
                    "variance_explained": [_r(v) for v in explained[:max(k, 2)]],
                    "components_used": k, "median_distance": _r(median_distance),
                    "outliers": [samples[i] for i in outlier_idx]}
        pc1 = design[:, 0]

    # covariates -----------------------------------------------------------
    covariate_columns = [c for c in (covariates or []) if c in obs.columns and c not in (group_column,)]
    covariate_rows = []
    for column in covariate_columns:
        labels = [str(v) for v in obs[column]]
        eta1 = _eta_squared(pc1, labels) if pca_info["components_used"] else 0.0
        covariate_rows.append({"column": column, "levels": len(set(labels)),
                               "eta2_pc1": _r(eta1) if pca_info["components_used"] else None,
                               "eta2_pc1_group": _r(_eta_squared(pc1, groups)) if pca_info["components_used"] else None})

    # sex markers ----------------------------------------------------------
    name_by_id = {str(k): str(v) for k, v in names.items()}
    present_names = set(name_by_id.values())
    sex_result: dict = {"assessed": False, "reason": "", "markers": {}, "calls": {}}
    species_to_try = [species] if species in SEX_MARKERS else list(SEX_MARKERS)
    for sp in species_to_try:
        markers = SEX_MARKERS[sp]
        female_present = [m for m in markers["female"] if m in present_names]
        male_present = [m for m in markers["male"] if m in present_names]
        if female_present and male_present:
            rows_f = [i for i, n in enumerate(name_by_id.values()) if n in female_present]
            rows_m = [i for i, n in enumerate(name_by_id.values()) if n in male_present]
            female_score = logcpm.iloc[rows_f].mean(axis=0)
            male_score = logcpm.iloc[rows_m].mean(axis=0)
            calls = {samples[i]: ("female" if female_score.iloc[i] > male_score.iloc[i] else "male")
                     for i in range(n_samples)}
            sex_result = {"assessed": True, "species": sp, "reason": "",
                          "markers": {"female": female_present, "male": male_present},
                          "calls": calls, "declared": None, "mismatches": []}
            break
    if not sex_result["assessed"]:
        sex_result["reason"] = "计数矩阵缺少完整的雌/雄标志基因（需要至少 1 个 Xist/TSIX 与 1 个 Y 连锁基因），未做性别校验"
    elif "sex" in obs.columns:
        declared = {samples[i]: _normalise_sex(obs["sex"].iloc[i]) for i in range(n_samples)}
        sex_result["declared"] = declared
        sex_result["mismatches"] = [s for s in samples if declared[s] and declared[s] != sex_result["calls"][s]]

    # issues ----------------------------------------------------------------
    issues: list[dict] = []
    if full_matrix:
        low = [samples[i] for i in range(n_samples) if library_size[i] < THRESHOLDS["min_library_size"]]
        if low:
            _issue(issues, "Q_LIBRARY_SIZE_FAIL", "fail", "library_size",
                   f"{len(low)} 个样本文库大小低于 {THRESHOLDS['min_library_size']:,}（测序深度不足）", low)
        warn_low = [samples[i] for i in range(n_samples)
                    if THRESHOLDS["min_library_size"] <= library_size[i] < THRESHOLDS["warn_library_size"]]
        if warn_low:
            _issue(issues, "Q_LIBRARY_SIZE_WARN", "warn", "library_size",
                   f"{len(warn_low)} 个样本文库大小低于 {THRESHOLDS['warn_library_size']:,}", warn_low)
    low_det = [samples[i] for i in range(n_samples)
               if detected_fraction[i] < THRESHOLDS["min_detected_fraction"]
               and detected[i] < THRESHOLDS["min_detected_genes"]]
    if low_det:
        _issue(issues, "Q_DETECTED_GENES_FAIL", "fail", "detected_genes",
               f"{len(low_det)} 个样本检出基因（计数≥{THRESHOLDS['detected_count']}）比例低于 "
               f"{THRESHOLDS['min_detected_fraction']:.0%}", low_det)
    warn_det = [samples[i] for i in range(n_samples)
                if samples[i] not in low_det
                and detected_fraction[i] < THRESHOLDS["warn_detected_fraction"]
                and detected[i] < THRESHOLDS["warn_detected_genes"]]
    if warn_det:
        _issue(issues, "Q_DETECTED_GENES_WARN", "warn", "detected_genes",
               f"{len(warn_det)} 个样本检出基因比例低于 {THRESHOLDS['warn_detected_fraction']:.0%}", warn_det)
    if full_matrix:
        low_complex = [samples[i] for i in range(n_samples) if top100[i] > THRESHOLDS["max_top100_share"]]
        if low_complex:
            _issue(issues, "Q_COMPLEXITY_FAIL", "fail", "complexity",
                   f"{len(low_complex)} 个样本前 100 个基因占比超过 {THRESHOLDS['max_top100_share']:.0%}（文库复杂度低）",
                   low_complex)
        warn_complex = [samples[i] for i in range(n_samples)
                        if THRESHOLDS["warn_top100_share"] < top100[i] <= THRESHOLDS["max_top100_share"]]
        if warn_complex:
            _issue(issues, "Q_COMPLEXITY_WARN", "warn", "complexity",
                   f"{len(warn_complex)} 个样本前 100 个基因占比超过 {THRESHOLDS['warn_top100_share']:.0%}", warn_complex)
    if min_within is not None:
        if min_within < THRESHOLDS["min_within_group_spearman"]:
            _issue(issues, "Q_CORRELATION_FAIL", "fail", "sample_correlation",
                   f"组内最小 Spearman 相关 {min_within:.3f} 低于 {THRESHOLDS['min_within_group_spearman']}")
        elif min_within < THRESHOLDS["warn_within_group_spearman"]:
            _issue(issues, "Q_CORRELATION_WARN", "warn", "sample_correlation",
                   f"组内最小 Spearman 相关 {min_within:.3f} 低于 {THRESHOLDS['warn_within_group_spearman']}")
    if pca_info["outliers"]:
        _issue(issues, "Q_PCA_OUTLIER_WARN", "warn", "pca_outlier",
               f"{len(pca_info['outliers'])} 个样本远离本组中心（>{THRESHOLDS['pca_outlier_factor']} 倍中位距离）",
               pca_info["outliers"])
    if suspected_swaps:
        _issue(issues, "Q_SAMPLE_SWAP_FAIL", "fail", "sample_swap",
               f"{len(suspected_swaps)} 个样本与本组其他样本的平均相关性低于与另一组的平均相关性（疑似样本互换或分组错误）",
               suspected_swaps)
    if sex_result["assessed"] and sex_result.get("mismatches"):
        _issue(issues, "Q_SEX_MISMATCH_FAIL", "fail", "sex_markers",
               f"{len(sex_result['mismatches'])} 个样本的标志基因性别与样本表声明不符", sex_result["mismatches"])
    for row in covariate_rows:
        if (row["eta2_pc1"] is not None and row["eta2_pc1_group"] is not None
                and row["eta2_pc1"] > THRESHOLDS["covariate_eta2_warn"]
                and row["eta2_pc1"] > row["eta2_pc1_group"]):
            _issue(issues, "Q_BATCH_WARN", "warn", "covariate_pc1",
                   f"协变量 {row['column']} 解释 PC1 方差的 {row['eta2_pc1']:.0%}，高于分组（{row['eta2_pc1_group']:.0%}），"
                   "可能存在批次效应；设计里若未纳入该协变量，结论需谨慎")

    status = "fail" if any(i["severity"] == "fail" for i in issues) else ("warn" if issues else "pass")
    verdict_text = {
        "pass": "全部适用检查通过",
        "warn": f"{len(issues)} 项警告，可交付但需在报告中说明",
        "fail": f"{sum(1 for i in issues if i['severity'] == 'fail')} 项未通过：不建议交付",
    }[status]
    not_assessed = []
    if not full_matrix:
        not_assessed += ["library_size", "complexity"]
    if not pca_info["components_used"]:
        not_assessed.append("pca_outlier")
    if not sex_result["assessed"]:
        not_assessed.append("sex_markers")

    sample_rows = []
    for i, sample in enumerate(samples):
        sample_rows.append({
            "sample": sample, "group": groups[i], "library_size": int(library_size[i]),
            "detected_genes": int(detected[i]), "detected_fraction": _r(detected_fraction[i]),
            "top100_share": _r(top100[i]), "mean_corr_own_group": _r(own_mean[i]),
            "pca_distance": _r(distances[i]), "pca_outlier": sample in pca_info["outliers"],
            "suspected_swap": sample in suspected_swaps,
            "sex_call": sex_result["calls"].get(sample) if sex_result["assessed"] else None,
        })

    report = {
        "schema": QC_SCHEMA,
        "n_samples": int(n_samples),
        "n_genes": int(n_genes),
        "group_column": group_column,
        "full_matrix": bool(full_matrix),
        "thresholds": dict(THRESHOLDS),
        "samples": sample_rows,
        "group_min_spearman": group_min,
        "min_within_group_spearman": min_within,
        "pca": pca_info,
        "covariates": covariate_rows,
        "sex": sex_result,
        "not_assessed": not_assessed,
        "issues": issues,
        "status": status,
        "recommend_delivery": status != "fail",
        "verdict": verdict_text,
    }
    if out_path is not None:
        out = Path(out_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return report


def format_qc(report: dict) -> str:
    """One-block console summary used by the CLI."""
    lines = [f"[qc] 状态：{report['status']}（{report['verdict']}）",
             f"     样本 {report['n_samples']} 个，基因 {report['n_genes']} 个"
             + ("" if report["full_matrix"] else f"（少于 {FULL_MATRIX_MIN_GENES} 个基因的子集矩阵：文库大小与复杂度不判定）")]
    for issue in report["issues"]:
        who = ("：" + ", ".join(issue["samples"])) if issue["samples"] else ""
        lines.append(f"     [{issue['severity']}] {issue['code']} {issue['message']}{who}")
    if report["not_assessed"]:
        lines.append("     未评估：" + ", ".join(report["not_assessed"]))
    return "\n".join(lines)


def cmd_qc(args) -> int:
    report = run_qc(args.counts, args.observations, args.out, sample_column=args.sample_column,
                    group_column=args.group_column, species=args.species,
                    covariates=args.covariate or [])
    print(format_qc(report))
    if args.out:
        print(f"[qc] 已写入 {args.out}")
    return 0 if report["recommend_delivery"] else 3