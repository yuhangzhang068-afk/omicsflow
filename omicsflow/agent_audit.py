"""After the analysis: check the numbers and the direction in a delivery package, line by line.

Every check returns ``PASS`` / ``FAIL`` / ``SKIP`` (with the reason). Nothing here trusts the
engine's own summary:

* ``lineage``      files hashed by Provenio at an earlier time still match (first audit only
                   creates the baseline and says so);
* ``direction``    the sign of log2FoldChange of the most significant genes is recomputed from
                   the normalised counts and the sample groups (target minus reference, mean of
                   log2(count+1)); a flipped contrast or swapped labels fails here;
* ``counts``       samples per group, rows in each result table, significant and up/down counts are
                   recomputed from the tables and compared with ``engine.json`` and with the
                   numbers printed in ``report.html``;
* ``trace``        the top genes' padj / log2FoldChange as printed in the table are found back in
                   the result table at the same gene (Provenio ``trace``);
* ``crosscheck``   agent-crosscheck's verify on the claims pack (SKIP when it is not installed).

Output: ``0.SupFile/agent/audit.json``, ``AUDIT.md`` and ``repro.sh`` next to it.
"""

from __future__ import annotations

import csv
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

AUDIT_SCHEMA = "omicsflow.audit/1"
DIRECTION_TOP = 50          # most significant genes whose sign is rechecked
DIRECTION_MIN_LFC = 0.5     # only genes with |reported log2FC| above this can FAIL on sign
DIRECTION_PASS_FRACTION = 1.0   # every checked gene must agree
TRACE_TOP = 3
REPO_ROOT = Path(__file__).resolve().parents[1]


def _read_tsv(path: Path) -> tuple[list[str], list[dict]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), [dict(r) for r in reader]


def find_provenio(explicit: str | Path | None = None) -> Path | None:
    candidates = [explicit, os.environ.get("PROVENIO_DIR"), REPO_ROOT / ".cache" / "vendor" / "provenio",
                  REPO_ROOT.parent / "provenio"]
    for item in candidates:
        if item and (Path(item) / "provenio" / "lineage.py").is_file():
            return Path(item)
    return None


def _lineage(provenio: Path, *args: str) -> tuple[int, dict]:
    result = subprocess.run([sys.executable, "-I", str(provenio / "provenio" / "lineage.py"), *args],
                            capture_output=True, text=True, timeout=300)
    try:
        payload = json.loads(result.stdout or "{}")
    except json.JSONDecodeError:
        payload = {"raw": result.stdout[-400:], "stderr": result.stderr[-400:]}
    return result.returncode, payload


def _check(cid: str, status: str, detail: str, **extra) -> dict:
    return {"id": cid, "status": status, "detail": detail, **extra}


def _groups(package: Path, engine: dict) -> dict[str, str]:
    obs = package / "0.SupFile" / "inputs" / "observations.tsv"
    design = package / "0.SupFile" / "inputs" / "design.yaml"
    group_col = None
    if design.is_file():
        match = re.search(r"group_column:\s*(\S+)", design.read_text(encoding="utf-8"))
        group_col = match.group(1).strip("'\"") if match else None
    header, rows = _read_tsv(obs)
    id_col = header[0]
    group_col = group_col if group_col in header else (engine["contrasts"][0].get("variable") if engine.get("contrasts") else None)
    if group_col not in header:
        raise ValueError(f"观测表里找不到分组列 {group_col!r}")
    return {r[id_col]: r[group_col] for r in rows}


def check_direction(package: Path, engine: dict) -> list[dict]:
    import numpy as np
    level = package / "4.Differential"
    header, counts = _read_tsv(level / engine["tables"]["normalised_counts"])
    gene_col = header[0]
    sample_cols = header[1:]
    by_sample = _groups(package, engine)
    matrix = {r[gene_col]: np.array([float(r[c] or 0) for c in sample_cols]) for r in counts}
    out = []
    for contrast in engine["contrasts"]:
        ref, tgt = contrast["reference"], contrast["target"]
        ref_idx = [i for i, s in enumerate(sample_cols) if by_sample.get(s) == ref]
        tgt_idx = [i for i, s in enumerate(sample_cols) if by_sample.get(s) == tgt]
        if not ref_idx or not tgt_idx:
            out.append(_check(f"direction:{contrast['id']}", "FAIL",
                              f"归一化计数里找不到 {ref} 或 {tgt} 的样本（{len(ref_idx)}/{len(tgt_idx)}）"))
            continue
        _, table = _read_tsv(level / "differential" / f"{contrast['id']}.tsv")
        scored = []
        for r in table:
            try:
                padj = float(r["padj"])
                lfc = float(r["log2FoldChange"])
            except (ValueError, KeyError):
                continue
            if math.isnan(padj) or math.isnan(lfc) or r["gene_id"] not in matrix:
                continue
            scored.append((padj, r["gene_id"], lfc))
        scored.sort()
        checked = disagree = 0
        examples = []
        for padj, gene, lfc in scored[:DIRECTION_TOP]:
            if abs(lfc) < DIRECTION_MIN_LFC:
                continue
            row = np.log2(matrix[gene] + 1)
            recomputed = float(row[tgt_idx].mean() - row[ref_idx].mean())
            checked += 1
            if recomputed * lfc < 0:
                disagree += 1
                if len(examples) < 3:
                    examples.append({"gene": gene, "reported": lfc, "recomputed": round(recomputed, 3)})
        if checked == 0:
            out.append(_check(f"direction:{contrast['id']}", "SKIP", "没有 |log2FC| ≥ "
                              f"{DIRECTION_MIN_LFC} 的显著基因可供重算方向"))
        elif disagree / checked > 1 - DIRECTION_PASS_FRACTION:
            out.append(_check(f"direction:{contrast['id']}", "FAIL",
                              f"{checked} 个基因中 {disagree} 个方向与重算不一致（{tgt} vs {ref}）", examples=examples))
        else:
            out.append(_check(f"direction:{contrast['id']}", "PASS",
                              f"最显著的 {checked} 个基因（|log2FC|≥{DIRECTION_MIN_LFC}）方向与归一化计数重算一致（{tgt} vs {ref}）"))
    return out


def check_counts(package: Path, engine: dict) -> list[dict]:
    out = []
    by_sample = _groups(package, engine)
    n_samples = len(engine["samples"])
    out.append(_check("counts:samples", "PASS" if n_samples == len(by_sample) else "FAIL",
                      f"engine.json 样本数 {n_samples}，观测表 {len(by_sample)}"))
    report_path = package / "6.Report" / "report.html"
    report = report_path.read_text(encoding="utf-8") if report_path.is_file() else ""
    # strip embedded images so digits inside base64 cannot match
    text = re.sub(r"data:[^\"')]+", "", report)
    alpha = float(engine["alpha"])
    for contrast in engine["contrasts"]:
        _, table = _read_tsv(package / "4.Differential" / "differential" / f"{contrast['id']}.tsv")
        sig = up = down = 0
        for r in table:
            try:
                padj, lfc = float(r["padj"]), float(r["log2FoldChange"])
            except (ValueError, KeyError):
                continue
            if padj < alpha:
                sig += 1
                up += lfc > 0
                down += lfc < 0
        stated = (contrast.get("n_significant"), contrast.get("n_up"), contrast.get("n_down"))
        recomputed = (sig, int(up), int(down))
        ok = tuple(stated) == recomputed
        out.append(_check(f"counts:{contrast['id']}", "PASS" if ok else "FAIL",
                          f"显著基因（padj<{alpha}）重算 {recomputed[0]}（上调 {recomputed[1]}/下调 {recomputed[2]}），"
                          f"engine.json 记录 {stated[0]}（{stated[1]}/{stated[2]}）"))
        if report:
            plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", text))
            stated_in_report = re.findall(r"基因\s*(\d+)\s*个（上调\s*(\d+)，下调\s*(\d+)）", plain)
            target = (str(sig), str(int(up)), str(int(down)))
            if not stated_in_report:
                out.append(_check(f"report:{contrast['id']}", "SKIP", "报告里没有“基因 N 个（上调 U，下调 D）”句式，无法对账"))
            else:
                shown = target in stated_in_report
                out.append(_check(f"report:{contrast['id']}", "PASS" if shown else "FAIL",
                                  f"报告写的（N/上调/下调）{sorted(set(stated_in_report))[:3]}，重算 {target}"))
        else:
            out.append(_check(f"report:{contrast['id']}", "SKIP", "交付包里没有 6.Report/report.html"))
    return out


def check_lineage(package: Path, provenio: Path | None) -> list[dict]:
    if provenio is None:
        return [_check("lineage", "SKIP", "未找到 Provenio（设置 PROVENIO_DIR 或放在仓库同级 provenio/）")]
    record_file = package / "provenio_lineage.json"
    if not record_file.is_file():
        inputs = package / "0.SupFile" / "inputs"
        args = ["record", "--package", str(package), "--input", str(inputs)]
        code, payload = _lineage(provenio, *args)
        return [_check("lineage", "PASS" if code == 0 else "FAIL",
                       "首次审计：已为结果文件建立哈希基线（之后每次审计会与它比对）"
                       if code == 0 else f"建立基线失败：{payload}", baseline_created=code == 0)]
    code, payload = _lineage(provenio, "verify", "--package", str(package))
    if code == 0:
        return [_check("lineage", "PASS", "结果文件与输入文件与登记时的哈希一致")]
    return [_check("lineage", "FAIL", "结果或输入文件与登记不一致",
                   changed_inputs=payload.get("changed_inputs"), changed_outputs=payload.get("changed_outputs"))]


def check_trace(package: Path, engine: dict, provenio: Path | None) -> list[dict]:
    if provenio is None or not (package / "provenio_lineage.json").is_file():
        return [_check("trace", "SKIP", "没有 Provenio 记录，无法回查数字")]
    contrast = engine["contrasts"][0]
    _, table = _read_tsv(package / "4.Differential" / "differential" / f"{contrast['id']}.tsv")
    ranked = []
    for r in table:
        try:
            ranked.append((float(r["padj"]), r))
        except (ValueError, KeyError):
            pass
    ranked.sort(key=lambda t: t[0])
    results, bad = 0, []
    for _, r in ranked[:TRACE_TOP]:
        for column in ("log2FoldChange", "padj"):
            token = f"{float(r[column]):.4g}"
            code, payload = _lineage(provenio, "trace", "--package", str(package), token)
            hits = payload.get("hits") or []
            found = any(h.get("row") == r["gene_id"] and h.get("column") == column for h in hits)
            results += 1
            if not found:
                bad.append({"gene": r["gene_id"], "column": column, "value": token})
    return [_check("trace", "PASS" if not bad else "FAIL",
                   f"前 {TRACE_TOP} 个基因的 log2FC 与 padj 共 {results} 个数字回查到结果表对应基因"
                   if not bad else f"{len(bad)} 个数字没有回查到对应基因", missing=bad[:5])]


def check_crosscheck(package: Path) -> list[dict]:
    from . import crosscheck as cc
    root = cc.find_crosscheck()
    if root is None:
        return [_check("crosscheck", "SKIP", "未找到 agent-crosscheck（CROSSCHECK_DIR 或 .cache/vendor/agent-crosscheck）")]
    try:
        from .claims_pack import build_pack
        info = build_pack(package, package / "0.SupFile" / "agent" / "crosscheck_pack")
        res = cc.run(info["pack"], root, reproducible=True)
    except Exception as exc:
        return [_check("crosscheck", "FAIL", f"{type(exc).__name__}: {exc}")]
    summary = res["verify"]["summary"]
    bad = {k: v for k, v in (summary or {}).items() if k in ("refuted", "invalid", "unverifiable") and v}
    status = "PASS" if res["verify"]["exit_code"] == 0 and not bad else "FAIL"
    return [_check("crosscheck", status, f"crosscheck verify 退出码 {res['verify']['exit_code']}，汇总 {json.dumps(summary, ensure_ascii=False)}")]


def audit_package(package: str | Path, *, provenio: str | Path | None = None, use_crosscheck: bool = True) -> dict:
    package = Path(package).resolve()
    engine_path = package / "4.Differential" / "engine.json"
    if not engine_path.is_file():
        raise ValueError(f"{package} 里没有 4.Differential/engine.json，不是 RNA-seq 差异交付包")
    engine = json.loads(engine_path.read_text(encoding="utf-8"))
    prov = find_provenio(provenio)
    checks = []
    checks += check_lineage(package, prov)
    checks += check_direction(package, engine)
    checks += check_counts(package, engine)
    checks += check_trace(package, engine, prov)
    if use_crosscheck:
        checks += check_crosscheck(package)
    failed = [c for c in checks if c["status"] == "FAIL"]
    result = {"schema": AUDIT_SCHEMA, "package": package.name, "verdict": "FAIL" if failed else "PASS",
              "n_pass": sum(c["status"] == "PASS" for c in checks), "n_fail": len(failed),
              "n_skip": sum(c["status"] == "SKIP" for c in checks), "checks": checks,
              "thresholds": {"direction_top": DIRECTION_TOP, "direction_min_abs_log2fc": DIRECTION_MIN_LFC,
                             "trace_top": TRACE_TOP}}
    write_outputs(package, result, engine)
    return result


def write_outputs(package: Path, result: dict, engine: dict) -> None:
    out = package / "0.SupFile" / "agent"
    out.mkdir(parents=True, exist_ok=True)
    (out / "audit.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    mark = {"PASS": "通过", "FAIL": "不一致", "SKIP": "未执行"}
    lines = [f"# 分析后回查：{result['verdict']}", "",
             f"通过 {result['n_pass']} 项，不一致 {result['n_fail']} 项，未执行 {result['n_skip']} 项。", "",
             "| 检查 | 结果 | 说明 |", "|---|---|---|"]
    lines += [f"| `{c['id']}` | {mark[c['status']]} | {c['detail']} |" for c in result["checks"]]
    lines += ["", "固定阈值：" + json.dumps(result["thresholds"], ensure_ascii=False),
              "未执行项不等于通过；“未执行”的原因写在说明里。", ""]
    (out / "AUDIT.md").write_text("\n".join(lines), encoding="utf-8")
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, capture_output=True, text=True).stdout.strip()
    repro = ["#!/usr/bin/env bash", "# 复跑本交付包的回查（命令与环境记录）",
             f"# omicsflow git: {commit or '未知'}；引擎 {engine.get('engine')} {engine.get('engine_version')}；"
             f"alpha={engine.get('alpha')}", "set -euo pipefail",
             f"cd \"{REPO_ROOT}\"", f"python -m omicsflow agent audit --package \"{package}\"", ""]
    (out / "repro.sh").write_text("\n".join(repro), encoding="utf-8")
