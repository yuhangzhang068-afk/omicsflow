#!/usr/bin/env python3
"""Three client-scenario drills (16S, bulk RNA-seq, single-cell).

Public data only (the same registered public caches used by ``omicsflow gate``);
no customer or lab data is read. Each scenario starts from files staged under
``received/`` as if handed over by a client, runs the real CLI, then writes a
one-page summary and a quote under ``.cache/client_scenarios/<scenario>/``.
The consolidated evidence is written to ``docs/client_scenarios_result.json``.

Usage:
    PYTHONPATH=. .venv-sc/bin/python scripts/gate/client_scenarios.py
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_ROOT = ROOT / ".cache" / "client_scenarios"
DOC_JSON = ROOT / "docs" / "client_scenarios_result.json"
DOC_MD = ROOT / "docs" / "CLIENT_SCENARIOS.md"
PY = os.environ.get("OMICSFLOW_PYTHON", sys.executable)
ENV = dict(os.environ, PYTHONPATH=str(ROOT))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run(cmd: list[str], *, cwd: Path = ROOT, timeout: int = 1800) -> dict:
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=str(cwd), env=ENV, text=True, capture_output=True, timeout=timeout)
    def clean(text: str) -> str:
        return text.replace(str(ROOT), ".")
    return {
        "cmd": clean(" ".join(cmd)), "exit_code": proc.returncode,
        "seconds": round(time.time() - t0, 3),
        "stdout_tail": clean(proc.stdout[-1000:]), "stderr_tail": clean(proc.stderr[-1000:]),
    }


def read_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def count_files(root: Path) -> int:
    return sum(1 for p in root.rglob("*") if p.is_file()) if root.is_dir() else 0


def find_report(delivery: Path) -> str | None:
    for rel in ("6.Report/report.html", "report.html", "99.Report/report.html"):
        if (delivery / rel).is_file():
            return rel
    return None


def crosscheck_summary(delivery: Path) -> dict:
    for rel in ("0.SupFile/crosscheck_run.json", "98.SupFile/crosscheck_run.json"):
        data = read_json(delivery / rel)
        if data:
            s = (data.get("verify") or {}).get("summary") or {}
            return {"ran": bool(data.get("ran")), "total": s.get("total"), "verified": s.get("verified"),
                    "refuted": s.get("refuted"), "partial": s.get("partial"), "record": rel}
    return {"ran": False}


def write_onepager(path: Path, *, title: str, scenario: str, dataset: str, delivery: Path,
                   report_rel: str | None, cc: dict, quote: dict, notes: list[str],
                   inputs: list[dict]) -> None:
    files = count_files(delivery)
    size = sum(p.stat().st_size for p in delivery.rglob("*") if p.is_file())
    cc_text = (f"{cc.get('verified')}/{cc.get('total')} VERIFIED，{cc.get('refuted')} REFUTED"
               if cc.get("ran") else "未运行（此独立入口未生成 crosscheck_pack）")
    lines = [
        f"# 交付项目一页纸 · {title}", "",
        f"- 演练场景：{scenario}（公开数据 `{dataset}`；未使用任何客户或课题组真实数据）",
        f"- 交付包：`{delivery.relative_to(ROOT).as_posix()}`（{files} 个文件，{size:,} 字节）",
        f"- 主报告：`{report_rel}`" if report_rel else "- 主报告：无（见产物目录）",
        f"- 数值核对：{cc_text}", "",
        "## 客户给了什么", "",
    ]
    for item in inputs:
        lines.append(f"- `{item['name']}`（{item['bytes']:,} 字节，sha256 `{item['sha256'][:16]}…`）")
    lines += ["", "## 交付了什么", "",
              "- 结果包：输入副本/校验、QC、分析结果表、图件、报告、`delivery.json`、软件版本与运行参数；",
              "- 本一页纸：项目范围、关键输出、数值核对结果与报价（本文件同目录）。", "",
              "## 关键计算输出", ""]
    lines += [f"- {n}" for n in notes]
    lines += ["", "## 报价（示例费率，可按合同调整）", "",
              f"- 样本数：{quote.get('samples')}；分析：{', '.join(quote.get('analyses') or [])}；复杂度：{quote.get('complexity')}",
              f"- 合计：**{quote.get('total')} {quote.get('currency')}**；工时估算：{quote.get('labor_hours_total')} 人时",
              "- 范围与排除项、免责声明见 `docs/DISCLAIMER.md`；不构成临床诊断或生物学结论。", ""]
    path.write_text("\n".join(lines), encoding="utf-8")


def quote_for(samples: int, analysis: str, out: Path) -> dict:
    r = run([PY, "-m", "omicsflow", "quote", "--samples", str(samples),
             "--analyses", analysis, "--out", str(out)])
    q = read_json(out) or {}
    return {"cmd": r["cmd"], "exit_code": r["exit_code"], "seconds": r["seconds"], "quote": q}


def scenario_16s() -> dict:
    ws = OUT_ROOT / "16s"
    if ws.exists():
        shutil.rmtree(ws)
    rec = ws / "received"
    rec.mkdir(parents=True)
    src_table = ROOT / ".cache/gate/amplicon_dietswap/run1/inputs/table.tsv"
    src_obs = ROOT / ".cache/gate/amplicon_dietswap/run1/inputs/observations.tsv"
    shutil.copy2(src_table, rec / "table.tsv")
    shutil.copy2(src_obs, rec / "observations.tsv")
    inputs = [{"name": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)}
              for p in (rec / "table.tsv", rec / "observations.tsv")]
    n_samples = sum(1 for _ in (rec / "observations.tsv").open(encoding="utf-8")) - 1
    registry = read_json(ROOT / "datasets/gate_registry.json") or {}
    base = next(x for x in registry["datasets"] if x["id"] == "amplicon_dietswap")
    entry = json.loads(json.dumps(base))
    entry["id"] = "client_16s"
    entry["title"] = "客户演练 16S（公开 dietswap 输入，按客户文件接入）"
    entry["input"] = {
        "table": str((rec / "table.tsv").relative_to(ROOT)),
        "observations": str((rec / "observations.tsv").relative_to(ROOT)),
        "group_column": "group", "reference": "AFR", "target": "AAM",
        "min_features": 50, "permutations": 999, "seed": 123,
        "alpha": 0.05, "alpha_da": 0.05, "timeout": 1800,
        "vegan_script": "scripts/amplicon/vegan_reference.R",
    }
    reg_path = ws / "registry.json"
    reg_path.write_text(json.dumps({"schema": registry["schema"], "datasets": [entry]},
                                   ensure_ascii=False, indent=2), encoding="utf-8")
    gate_out = ws / "gate_out"
    r_gate = run([PY, "-m", "omicsflow", "gate", "--registry", str(reg_path),
                  "--dataset", "client_16s", "--out", str(gate_out), "--report-dir", str(gate_out)])
    report = read_json(gate_out / "gate_report.json") or {}
    ds = (report.get("datasets") or [{}])[0]
    delivery = gate_out / "client_16s" / "run1" / "delivery"
    if not delivery.is_dir():
        delivery = ws / "delivery_missing"
    cc = crosscheck_summary(delivery)
    q = quote_for(n_samples, "amplicon", ws / "quote.json")
    notes = [f"gate 状态：{ds.get('status_text') or ('PASS' if ds.get('passed') else 'FAIL')}；单次耗时 {ds.get('timing', {}).get('single_run_seconds')} s",
             "16S 由 gate 客户注册表直接读取 `received/table.tsv` 与 `observations.tsv`，未重新导出公共数据。"]
    amp = read_json(delivery / "4.Differential" / "analysis" / "amplicon.json") or {}
    if isinstance(amp, dict) and amp.get("da"):
        notes.append(f"差异丰度共识阳性特征数（alpha_da={amp['da'].get('alpha_da')}）：{amp['da'].get('n_consensus_significant')} / {amp['da'].get('n_features')}")
    write_onepager(ws / "onepager.md", title="客户演练·16S 扩增子", scenario="16S 扩增子",
                   dataset="amplicon_dietswap", delivery=delivery, report_rel=find_report(delivery),
                   cc=cc, quote=q.get("quote") or {}, notes=notes, inputs=inputs)
    blockers = []
    if r_gate["exit_code"] != 0:
        blockers.append("gate 退出码非 0：" + r_gate["stdout_tail"][-300:])
    if (cc.get("refuted") or 0) != 0:
        blockers.append(f"数值核对 REFUTED={cc.get('refuted')}")
    return {
        "scenario": "16s", "dataset": "client_16s", "samples": n_samples,
        "inputs": inputs, "delivery": str(delivery.relative_to(ROOT)),
        "files": count_files(delivery), "report": find_report(delivery),
        "crosscheck": cc, "quote": q.get("quote"),
        "steps": [r_gate, {"cmd": q["cmd"], "exit_code": q["exit_code"], "seconds": q["seconds"]}],
        "seconds": round(sum(s["seconds"] for s in [r_gate, q]), 3),
        "blockers": blockers, "passed": not blockers,
        "onepager": str((ws / "onepager.md").relative_to(ROOT)),
    }


def scenario_rnaseq() -> dict:
    ws = OUT_ROOT / "rnaseq"
    if ws.exists():
        shutil.rmtree(ws)
    rec = ws / "received"
    rec.mkdir(parents=True)
    src_counts = ROOT / ".cache/o19/data/rnaseq_featurecounts_merged_gene_counts.tsv"
    src_samples = ROOT / ".cache/o19/inputs/samplesheet.csv"
    shutil.copy2(src_counts, rec / "counts.tsv")
    shutil.copy2(src_samples, rec / "samplesheet.csv")
    inputs = [{"name": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)}
              for p in (rec / "counts.tsv", rec / "samplesheet.csv")]
    n_samples = sum(1 for _ in (rec / "samplesheet.csv").open(encoding="utf-8")) - 1
    proj = ws / "project"
    r_init = run([PY, "-m", "omicsflow", "project", "init", "--dir", str(proj),
                  "--name", "client_rnaseq", "--counts", str(rec / "counts.tsv"),
                  "--samplesheet", str(rec / "samplesheet.csv"), "--yes"])
    r_run = run([PY, "-m", "omicsflow", "project", "run", "--dir", str(proj)])
    manifest = read_json(proj / "run_manifest.json") or {}
    delivery = proj / "results"
    cc = crosscheck_summary(delivery)
    q = quote_for(n_samples, "rnaseq", ws / "quote.json")
    notes = [f"project run 退出码 {r_run['exit_code']}；交付文件数 {count_files(delivery)}",
             f"阶段状态：" + "；".join(f"{k}={'ok' if v else 'not-ok'}"
                                        for k, v in (manifest.get("stages") or manifest.get("stage_status") or {}).items())
             if (manifest.get("stages") or manifest.get("stage_status")) else "运行清单已写入 run_manifest.json"]
    write_onepager(ws / "onepager.md", title="客户演练·bulk RNA-seq", scenario="bulk RNA-seq",
                   dataset="rnaseq_o19", delivery=delivery, report_rel=find_report(delivery),
                   cc=cc, quote=q.get("quote") or {}, notes=notes, inputs=inputs)
    blockers = []
    for r in (r_init, r_run):
        if r["exit_code"] != 0:
            blockers.append("命令失败：" + r["cmd"] + " :: " + (r["stderr_tail"] or r["stdout_tail"])[-300:])
    if (cc.get("refuted") or 0) != 0:
        blockers.append(f"数值核对 REFUTED={cc.get('refuted')}")
    return {
        "scenario": "rnaseq", "dataset": "rnaseq_o19", "samples": n_samples,
        "inputs": inputs, "delivery": str(delivery.relative_to(ROOT)),
        "files": count_files(delivery), "report": find_report(delivery),
        "crosscheck": cc, "quote": q.get("quote"),
        "steps": [r_init, r_run, {"cmd": q["cmd"], "exit_code": q["exit_code"], "seconds": q["seconds"]}],
        "seconds": round(r_init["seconds"] + r_run["seconds"] + q["seconds"], 3),
        "blockers": blockers, "passed": not blockers,
        "onepager": str((ws / "onepager.md").relative_to(ROOT)),
    }


def scenario_scrna() -> dict:
    ws = OUT_ROOT / "scrna"
    if ws.exists():
        shutil.rmtree(ws)
    rec = ws / "received"
    rec.mkdir(parents=True)
    src = ROOT / ".cache/scrna/pbmc3k/filtered_gene_bc_matrices/hg19"
    shutil.copytree(src, rec / "10x")
    inputs = [{"name": f"10x/{p.name}", "bytes": p.stat().st_size, "sha256": sha256(p)}
              for p in sorted((rec / "10x").iterdir()) if p.is_file()]
    delivery = ws / "delivery"
    r = run([PY, "-m", "omicsflow", "scrna", "--input", str(rec / "10x"),
             "--out", str(delivery), "--name", "client_pbmc3k", "--organism", "human"])
    cc = crosscheck_summary(delivery)
    q = quote_for(1, "scrna", ws / "quote.json")
    summary = read_json(delivery / "summary.json") or {}
    notes = [f"scrna 退出码 {r['exit_code']}；交付文件数 {count_files(delivery)}",
             f"输入细胞 {summary.get('n_cells_input')} → QC/双细胞过滤后 {summary.get('n_cells_filtered')}；基因 {summary.get('n_genes_input')} → {summary.get('n_genes_filtered')}",
             "生物学样本数按 1 个 donor 计（PBMC3k 是单样本公开数据；报价按生物学样本数而非细胞数）"]
    write_onepager(ws / "onepager.md", title="客户演练·单细胞转录组", scenario="单细胞 RNA-seq",
                   dataset="sc_pbmc3k", delivery=delivery, report_rel=find_report(delivery),
                   cc=cc, quote=q.get("quote") or {}, notes=notes, inputs=inputs)
    blockers = []
    if r["exit_code"] != 0:
        blockers.append("scrna 失败：" + (r["stderr_tail"] or r["stdout_tail"])[-300:])
    if (cc.get("refuted") or 0) != 0:
        blockers.append(f"数值核对 REFUTED={cc.get('refuted')}")
    if not cc.get("ran"):
        blockers.append("crosscheck 未运行")
    return {
        "scenario": "scrna", "dataset": "sc_pbmc3k", "samples": 1,
        "inputs": inputs, "delivery": str(delivery.relative_to(ROOT)),
        "files": count_files(delivery), "report": find_report(delivery),
        "crosscheck": cc, "quote": q.get("quote"),
        "steps": [r, {"cmd": q["cmd"], "exit_code": q["exit_code"], "seconds": q["seconds"]}],
        "seconds": round(r["seconds"] + q["seconds"], 3),
        "blockers": blockers, "passed": not blockers,
        "onepager": str((ws / "onepager.md").relative_to(ROOT)),
    }


def main() -> int:
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    results = [scenario_16s(), scenario_rnaseq(), scenario_scrna()]
    payload = {
        "schema": "omicsflow.client_scenarios/1",
        "date": time.strftime("%Y-%m-%d"),
        "omicsflow_version": (re.search(r"__version__\s*=\s*[\"']([^\"']+)", (ROOT / "omicsflow/__init__.py").read_text(encoding="utf-8")) or [None, None])[1],
        "note": "公开数据演练；不读取客户或课题组真实数据。",
        "total_seconds": round(time.time() - t0, 3),
        "scenarios": results,
    }
    DOC_JSON.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    lines = [
        "# 三客户场景演练记录（16S / bulk RNA-seq / 单细胞）", "",
        "公开数据、本机真实 CLI 运行；结果 JSON：`docs/client_scenarios_result.json`。",
        "重跑：`PYTHONPATH=. .venv-sc/bin/python scripts/gate/client_scenarios.py`（工作目录 `.cache/client_scenarios/`）。", "",
        "| 场景 | 输入 | 交付包文件 | 报告 | 数值核对 | 墙钟 (s) | 报价 | 结果 |",
        "|---|---|---:|---|---|---:|---:|---|",
    ]
    for r in results:
        cc = r.get("crosscheck") or {}
        cc_text = f"{cc.get('verified')}/{cc.get('total')} VERIFIED / {cc.get('refuted')} REFUTED" if cc.get("ran") else "未运行"
        q = r.get("quote") or {}
        lines.append(f"| {r['scenario']} | {r['dataset']} | {r['files']} | `{r['report']}` | {cc_text} | "
                     f"{r['seconds']} | {q.get('total', '—')} {q.get('currency', '')} | "
                     f"{'通过' if r['passed'] else '有卡点'} |")
    lines += ["", "## 卡点与限制", ""]
    any_blocker = False
    for r in results:
        for b in r.get("blockers") or []:
            any_blocker = True
            lines.append(f"- `{r['scenario']}`：{b}")
    if not any_blocker:
        lines.append("- 无阻塞项；限制：16S 独立 `omicsflow amplicon` 输出仍非诺禾编号目录，本演练用 `gate` 客户注册表入口生成编号交付包；单细胞未在客户演练中跑 R 参考对照。")
    lines += ["", "## 每个场景的一页纸与报价", ""]
    for r in results:
        lines.append(f"- `{r['scenario']}`：`{r['onepager']}`")
    DOC_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"total_seconds={payload['total_seconds']} passed={sum(1 for r in results if r['passed'])}/{len(results)}")
    return 0 if all(r["passed"] for r in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
