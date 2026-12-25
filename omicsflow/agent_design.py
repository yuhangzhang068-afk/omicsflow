"""Design review before an analysis: the question, the design, and what would make it invalid.

``plan_design`` reads a sample sheet (and optionally the count matrix) and answers five things
without running any model:

* group sizes (one sample per level cannot estimate variance);
* confounding: a column that separates the groups as well as the group column does (batch,
  donor, sex, plate ...), so the group effect cannot be told apart from it;
* pairing: a subject column in which every subject sits in both groups; ignoring it throws away
  the pairing and inflates the error (the model needs the column as a covariate);
* pseudo-replication: several rows that are one biological unit (a subject appearing twice in the
  same group, technical-replicate names, near-identical count columns) counted as independent;
* what was not checked (columns that are not in the sheet cannot be inspected).

Rules are fixed here, not tuned per dataset; changing one must be recorded in DECISIONS.md.
The verdict is ``PROCEED`` (no finding), ``ADJUST`` (fixable by a recommended option, e.g.
``--batch-column donor``) or ``BLOCK`` (the question cannot be answered from this design).
"""

from __future__ import annotations

import csv
import itertools
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

CARD_SCHEMA = "omicsflow.design_card/1"

# a column whose name looks like one of these is treated as a nuisance candidate
NUISANCE_NAME = re.compile(
    r"(batch|lane|run|donor|subject|patient|individual|animal|mouse|cage|litter|sex|gender|plate|"
    r"date|center|centre|site|operator|flowcell|library|prep|pair|block|replicate_set)", re.I)
SUBJECT_NAME = re.compile(r"(donor|subject|patient|individual|animal|mouse|cage|litter|pair|block)", re.I)
TECH_REP = re.compile(r"(tech(nical)?[_\-. ]?rep|techrep|_t\d+$|[_\-.]r\d+_t\d+|rep[_\-.]?[a-z]$)", re.I)
# columns that only describe the sequencing file or the sample itself; never nuisance variables
IGNORED_COLUMNS = re.compile(r"(fastq|md5|url|path|ftp|aspera|galaxy|bytes|base_count|read_count|"
                             r"accession|alias|title|description|name$)", re.I)
HIGH_CORRELATION = 0.9999     # two different samples with log-count correlation above this
NEAR_CONFOUNDED_V = 0.8       # Cramer's V between group and a nuisance column


def read_table(path: str | Path) -> tuple[list[str], list[dict]]:
    text = Path(path).read_text(encoding="utf-8-sig")
    dialect = csv.excel_tab if text.split("\n", 1)[0].count("\t") >= text.split("\n", 1)[0].count(",") else csv.excel
    reader = csv.DictReader(text.splitlines(), dialect=dialect)
    return list(reader.fieldnames or []), [dict(r) for r in reader]


def _cramers_v(a: list[str], b: list[str]) -> float:
    table: dict[tuple[str, str], int] = Counter(zip(a, b))
    rows, cols = sorted(set(a)), sorted(set(b))
    n = len(a)
    if n == 0 or len(rows) < 2 or len(cols) < 2:
        return 0.0
    chi2 = 0.0
    for r in rows:
        for c in cols:
            expected = a.count(r) * b.count(c) / n
            chi2 += (table.get((r, c), 0) - expected) ** 2 / expected
    return math.sqrt(chi2 / (n * (min(len(rows), len(cols)) - 1)))


def _finding(code: str, level: str, message: str, advice: str, **extra) -> dict:
    return {"code": code, "level": level, "message": message, "advice": advice, **extra}


def _count_correlations(matrix: str | Path, samples: list[str]) -> list[tuple[str, str, float]]:
    """Pairs of different samples whose log1p counts are almost the same vector."""
    import numpy as np
    header, rows = read_table(matrix)
    sample_cols = [c for c in header[1:] if c in set(samples)]
    if len(sample_cols) < 2:
        return []
    values = np.array([[float(r[c] or 0) for c in sample_cols] for r in rows], dtype=float)
    keep = values.sum(axis=1) > 0
    logged = np.log1p(values[keep])
    corr = np.corrcoef(logged, rowvar=False)
    out = []
    for i, j in itertools.combinations(range(len(sample_cols)), 2):
        if corr[i, j] >= HIGH_CORRELATION:
            out.append((sample_cols[i], sample_cols[j], float(corr[i, j])))
    return out


def plan_design(metadata: str | Path, *, group_column: str, sample_column: str | None = None,
                reference: str | None = None, target: str | None = None,
                batch_column: str | None = None, subject_column: str | None = None,
                matrix: str | Path | None = None, question: str | None = None) -> dict:
    header, rows = read_table(metadata)
    if group_column not in header:
        raise ValueError(f"样本表没有分组列 {group_column!r}；现有列：{header}")
    sample_column = sample_column or next((c for c in ("sample", "sample_id", "Sample", header[0]) if c in header), header[0])
    groups = sorted({r[group_column] for r in rows})
    if reference is None:
        lowered = {g.lower(): g for g in groups}
        reference = next((lowered[w] for w in ("untreated", "control", "ctrl", "vehicle", "wt", "healthy", "normal", "sham", "mcherry")
                          if w in lowered), groups[0])
    targets = [target] if target else [g for g in groups if g != reference]
    contrast_levels = {reference, *targets}
    used = [r for r in rows if r[group_column] in contrast_levels]
    labels = [r[group_column] for r in used]
    n_by_group = dict(Counter(labels))
    findings: list[dict] = []
    recommended: dict = {}
    not_checked: list[str] = []

    # 1. replicates ---------------------------------------------------------
    for level, n in sorted(n_by_group.items()):
        if n < 2:
            findings.append(_finding("E_REPLICATE_ONE", "BLOCK",
                                     f"分组 {level} 只有 {n} 个样本，没有组内重复，无法估计变异。",
                                     "补充生物学重复，或把该水平移出本次对比。", group=level))
        elif n == 2:
            findings.append(_finding("W_LOW_REPLICATE", "WARN",
                                     f"分组 {level} 只有 2 个样本，功效与离散度估计都不稳。",
                                     "结论只能写成探索性；条件允许每组 ≥3。", group=level))
    missing_level = [g for g in contrast_levels if g not in n_by_group]
    for level in missing_level:
        findings.append(_finding("E_CONTRAST_EMPTY_LEVEL", "BLOCK", f"对比用到的水平 {level} 在样本表里没有样本。",
                                 "检查 --reference/--target 的拼写。", group=level))

    # 2. candidate nuisance columns -----------------------------------------
    skip = {group_column, sample_column}
    for column in header:
        if column in skip or IGNORED_COLUMNS.search(column):
            continue
        values = [r.get(column, "") for r in used]
        distinct = set(values)
        if len(distinct) < 2 or len(distinct) == len(values):
            continue  # constant, or a per-sample label
        named = bool(NUISANCE_NAME.search(column)) or column in (batch_column, subject_column)
        if not named and len(distinct) > max(2, len(values) // 2):
            continue
        # identical partition to the group column: a relabelled group, unless the name says nuisance
        pairs = set(zip(labels, values))
        by_value: dict[str, set] = defaultdict(set)
        for g, v in pairs:
            by_value[v].add(g)
        perfectly = all(len(gs) == 1 for gs in by_value.values())
        v = _cramers_v(labels, values)
        modelled = column == batch_column
        if perfectly and named and not modelled:
            findings.append(_finding(
                "E_CONFOUNDED", "BLOCK",
                f"列 {column} 与分组 {group_column} 完全重合（每个 {column} 取值只出现在一个分组里）：分组效应与 {column} 效应无法区分。",
                "这个设计回答不了“分组是否有影响”；需要在每个分组里都有各 "
                f"{column} 取值的样本，或重新取样。", column=column, cramers_v=round(v, 3)))
        elif v >= NEAR_CONFOUNDED_V and named and not modelled:
            findings.append(_finding(
                "W_NEAR_CONFOUNDED", "WARN",
                f"列 {column} 与分组 {group_column} 高度相关（Cramér V={v:.2f}），分组效应部分被 {column} 解释。",
                f"把 {column} 作为协变量（--batch-column {column}），并在报告里写明残余混杂。",
                column=column, cramers_v=round(v, 3)))
            recommended.setdefault("batch_column", column)

    # 3. pairing and pseudo-replication via subject-like columns ------------
    subject_cols = [c for c in ([subject_column] if subject_column else []) + header
                    if c and c in header and c not in skip and SUBJECT_NAME.search(c) and not IGNORED_COLUMNS.search(c)]
    for column in dict.fromkeys(subject_cols):
        per_subject: dict[str, list[str]] = defaultdict(list)
        for r in used:
            per_subject[r.get(column, "")].append(r[group_column])
        if len(per_subject) == len(used):
            continue  # one row per subject: nothing paired, nothing repeated
        repeated_in_group = {s: Counter(g).most_common(1)[0] for s, g in per_subject.items()
                             if Counter(g).most_common(1)[0][1] > 1}
        in_both = [s for s, g in per_subject.items() if len(set(g)) >= 2]
        modelled = column == batch_column
        if repeated_in_group:
            units = {lvl: len({s for s, g in per_subject.items() if lvl in g}) for lvl in contrast_levels}
            low = [lvl for lvl, n in units.items() if n < 2]
            findings.append(_finding(
                "E_PSEUDOREPLICATION" if low else "W_PSEUDOREPLICATION", "BLOCK" if low else "WARN",
                f"列 {column} 里有 {len(repeated_in_group)} 个对象在同一分组内出现多次：这些行不是独立的生物学重复"
                f"（每组独立对象数 {units}）。",
                "合并技术重复（样本级求和）后再分析，或把该列作为随机/协变量处理；独立对象数 <2 的分组不能比较。",
                column=column, independent_units=units))
        if in_both and len(in_both) == len(per_subject) and not modelled:
            findings.append(_finding(
                "W_PAIRING_NOT_MODELLED", "ADJUST",
                f"列 {column} 显示每个对象在两个分组里都有样本（配对设计），但模型里没有它：配对信息被丢弃，检验偏保守。",
                f"加上 --batch-column {column}，让差异模型按对象校正。", column=column))
            recommended["batch_column"] = column
    # technical replicate names
    names = [r[sample_column] for r in used]
    techs = [n for n in names if TECH_REP.search(n)]
    if techs:
        findings.append(_finding("W_TECHNICAL_REPLICATE_NAME", "WARN",
                                 f"{len(techs)} 个样本名带技术重复标记（{', '.join(techs[:3])}…）。",
                                 "技术重复应先合并，再作为一个生物学样本进入分析。", samples=techs[:10]))

    # 4. identical count columns --------------------------------------------
    if matrix:
        try:
            twins = _count_correlations(matrix, names)
        except Exception as exc:  # unreadable matrix is reported, not hidden
            twins = []
            not_checked.append(f"计数矩阵未能读取（{type(exc).__name__}）")
        by_name = {r[sample_column]: r[group_column] for r in used}
        for a, b, c in twins:
            same = by_name.get(a) == by_name.get(b)
            findings.append(_finding(
                "W_NEAR_DUPLICATE_SAMPLES", "BLOCK" if c > 0.99999999 else "WARN",
                f"样本 {a} 与 {b} 的计数几乎相同（log 相关 {c:.6f}，{'同一分组' if same else '不同分组'}）："
                "可能是同一文库重复登记或样本互换。", "核对文库编号；确认后删除重复或更正标签。", samples=[a, b]))
    else:
        not_checked.append("未提供计数矩阵：没有检查重复文库/样本互换")

    # 5. what could not be checked -----------------------------------------
    columns_seen = [c for c in header if c not in skip and not IGNORED_COLUMNS.search(c)]
    not_checked.append("样本表之外的混杂（取样日期、操作者、试剂批次等）无法检查；设计卡只覆盖列："
                       + ", ".join(columns_seen[:12]) + ("…" if len(columns_seen) > 12 else ""))

    levels = [f["level"] for f in findings]
    verdict = "BLOCK" if "BLOCK" in levels else "ADJUST" if "ADJUST" in levels else "PROCEED"
    card = {
        "schema": CARD_SCHEMA,
        "question": question or f"{', '.join(targets)} 与 {reference} 相比，基因表达是否不同",
        "unit_of_analysis": f"样本表一行 = 一个样本（列 {sample_column}）；独立生物学单位见 findings",
        "group_column": group_column, "sample_column": sample_column, "reference": reference,
        "targets": targets, "group_sizes": n_by_group,
        "batch_column": batch_column, "findings": findings, "verdict": verdict,
        "recommended": recommended, "not_checked": not_checked,
        "inputs": {"metadata": str(metadata), "matrix": str(matrix) if matrix else None},
    }
    return card


def format_card(card: dict) -> str:
    icon = {"PROCEED": "可以直接分析", "ADJUST": "建议调整后分析", "BLOCK": "设计无法回答该问题，已拦截"}
    lines = [f"# 设计卡", "", f"**结论：{card['verdict']}（{icon[card['verdict']]}）**", "",
             f"- 问题：{card['question']}",
             f"- 分组列：`{card['group_column']}`；参考 `{card['reference']}`；目标 {', '.join(card['targets'])}",
             f"- 样本数：{json.dumps(card['group_sizes'], ensure_ascii=False)}",
             f"- 协变量/批次列：{card['batch_column'] or '无'}", ""]
    if card["findings"]:
        lines += ["## 发现", ""]
        for f in card["findings"]:
            lines.append(f"- [{f['level']}] `{f['code']}` {f['message']} → {f['advice']}")
        lines.append("")
    else:
        lines += ["## 发现", "", "- 没有发现混杂、配对未建模或伪重复。", ""]
    if card["recommended"]:
        lines += ["## 建议选项", "", *[f"- `--{k.replace('_', '-')} {v}`" for k, v in card["recommended"].items()], ""]
    lines += ["## 未检查项", "", *[f"- {x}" for x in card["not_checked"]], ""]
    return "\n".join(lines)


def write_card(card: dict, out_dir: str | Path) -> Path:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "design_card.json").write_text(json.dumps(card, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "design_card.md").write_text(format_card(card), encoding="utf-8")
    return out / "design_card.json"
