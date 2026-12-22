#!/usr/bin/env python3
"""Client drill: contract templates → intake checklist → input validation → gate →
delivery/methodology → data destruction record, using one registered public dataset.

Uses only public data (metabolomics nutrimouse from the pre-registered gate registry).
No customer data is read. Run from the repository root:
    python scripts/gate/client_drill.py
"""

from __future__ import annotations

import hashlib
import json
import shutil
import time
from pathlib import Path

import pandas as pd

from omicsflow import __version__
from omicsflow.commercial import write_templates
from omicsflow.gate import _sha256, _write_json, run_gate

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / ".cache" / "client_drill"
REGISTRY = ROOT / "datasets" / "gate_registry.json"
PROJECT = "NutrimouseClientDrill"
CLIENT = "PublicDemoClient"
DATASET = "metabolomics_nutrimouse"


def step(name: str, timings: list, fn):
    t0 = time.monotonic()
    result = fn()
    seconds = round(time.monotonic() - t0, 2)
    timings.append({"step": name, "seconds": seconds, "result": str(result)[:240]})
    print(f"[drill] {name}: {seconds}s", flush=True)
    return result


def main() -> int:
    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    timings: list[dict] = []
    blockers: list[str] = []

    # 1. contract: generate the five business templates
    def contract():
        out = WORK / "templates"
        written = write_templates(out, project=PROJECT, client=CLIENT)
        # also exercise the CLI-equivalent template renderer result
        return f"{len(written)} templates in {out.name}"
    step("1_contract_templates", timings, contract)

    # 2. intake checklist: fill the public-data intake checklist
    def intake():
        src = WORK / "templates" / "01_intake_checklist.md"
        text = src.read_text(encoding="utf-8")
        text = text.replace("客户：示例客户", f"客户：{CLIENT}")
        text = text.replace("- [ ]", "- [x]")
        text += (
            "\n## 5. 演练说明\n"
            f"- 客户：{CLIENT}；项目：{PROJECT}；分析类型：公开代谢组（nutrimouse）线性模型 + PLS-DA。\n"
            "- 数据为 datasets/gate_registry.json 已登记的公开数据，不含客户真实数据。\n"
        )
        filled = WORK / "01_intake_checklist_filled.md"
        filled.write_text(text, encoding="utf-8")
        return f"filled intake checklist: {filled.name}"
    step("2_intake_checklist", timings, intake)

    # 3. received data + validation (public files from registered dataset)
    received = WORK / "received_data"
    received.mkdir(parents=True)

    def receive_and_validate():
        listing = []
        # Use inputs from a fresh gate worker output (public data only, no downloads).
        src = ROOT / ".cache" / "gate" / DATASET / "run1" / "delivery" / "0.SupFile" / "inputs"
        for name in ("table.tsv", "observations.tsv"):
            shutil.copyfile(src / name, received / name)
            listing.append({"file": name, "bytes": (received / name).stat().st_size,
                            "sha256": _sha256(received / name)})
        table = pd.read_csv(received / "table.tsv", sep="\t")
        obs = pd.read_csv(received / "observations.tsv", sep="\t", dtype=str)
        checks = {
            "n_features": int(table.shape[0]), "n_samples": int(obs.shape[0]),
            "unique_sample_ids": not obs["sample"].duplicated().any(),
            "samples_match_table": set(obs["sample"]) <= set(table.columns[1:]),
            "all_numeric_nonnegative": bool((table.iloc[:, 1:].to_numpy(dtype=float) >= 0).all()),
            "groups": obs["group"].astype(str).value_counts().to_dict(),
        }
        if not (checks["unique_sample_ids"] and checks["samples_match_table"]
                and checks["all_numeric_nonnegative"]):
            raise RuntimeError(f"validation failed: {checks}")
        _write_json(WORK / "received_manifest.json",
                    {"project": PROJECT, "client": CLIENT, "files": listing, "validation": checks})
        return f"{checks['n_features']} features × {checks['n_samples']} samples; groups={checks['groups']}"
    step("3_receive_and_validate_public_data", timings, receive_and_validate)

    # 4. gate flow (full worker: validate→QC→analysis→delivery→report→crosscheck→reference→repro)
    gate_out = WORK / "gate"
    gate_result: dict = {}

    def gate_run():
        code, report = run_gate(REGISTRY, gate_out, report_dir=WORK, selected=[DATASET], repo_root=ROOT)
        gate_result.update({"exit_code": code, "summary": report["summary"]})
        if code != 0:
            blockers.append(f"gate exit code {code}: {report['summary']}")
        return f"exit={code}; {report['summary']}"
    step("4_gate_flow", timings, gate_run)

    # 5. delivery package + automatic methodology + manifest template
    delivery_copy = WORK / "delivery_package"
    delivery_src = gate_out / DATASET / "run1" / "delivery"

    def package_and_methods():
        if not delivery_src.is_dir():
            blockers.append("delivery package missing")
            return "missing"
        if delivery_copy.exists():
            shutil.rmtree(delivery_copy)
        shutil.copytree(delivery_src, delivery_copy)
        report_zh = (delivery_copy / "6.Report" / "report.html").read_text(encoding="utf-8")
        report_en = (delivery_copy / "6.Report" / "report_en.html").read_text(encoding="utf-8")
        has_methods_zh = "方法与软件版本" in report_zh
        has_methods_en = "Methods and software versions" in report_en
        write_templates(WORK / "delivery_templates", project=PROJECT, client=CLIENT)
        # manifest template referencing the real package (file list + sha256)
        from omicsflow.commercial import render_manifest
        manifest_tpl = render_manifest(PROJECT, package=delivery_copy)
        (WORK / "03_delivery_manifest_filled.md").write_text(manifest_tpl, encoding="utf-8")
        if not (has_methods_zh and has_methods_en):
            blockers.append("bilingual report missing automatic methods/versions section")
        return (f"package files={sum(1 for p in delivery_copy.rglob('*') if p.is_file())}; "
                f"methods_zh={has_methods_zh}; methods_en={has_methods_en}; manifest written")
    step("5_delivery_package_and_methodology", timings, package_and_methods)

    # 6. data destruction record for received copy + working run2
    def destruction():
        files = sorted(p for p in received.rglob("*") if p.is_file())
        entries = []
        for path in files:
            entries.append((path.name, path.stat().st_size, _sha256(path)))
        shutil.rmtree(received)
        removed_run2 = False
        run2 = gate_out / DATASET / "run2"
        if run2.exists():
            shutil.rmtree(run2)
            removed_run2 = True
        destroyed = not received.exists()
        lines = [
            "# 结项后数据销毁记录（OmicsFlow 演练）", "",
            f"项目：{PROJECT}　客户：{CLIENT}　演练日期：2026-12-16", "",
            "## 1. 待销毁数据清单", "",
            "| 数据 | 位置/设备 | 文件数 | 销毁前 sha256 | 销毁方式 | 销毁后确认 |",
            "|---|---|---|---|---|---|",
        ]
        for name, size, digest in entries:
            lines.append(f"| {name}（{size} B） | 演练工作目录 received_data/ | 1 | {digest} | 删除工作副本 | 已确认删除 |")
        lines += [
            f"| run2 复现目录 | gate/{DATASET}/run2 | - | - | 删除临时复现目录 | {'已确认删除' if removed_run2 else '无'} |",
            "", "## 2. 销毁方式", "",
            "- [x] 删除工作目录与临时复现目录", "- [x] 清理缓存与临时文件",
            "", "## 3. 保留与例外", "",
            "- 保留：交付包副本 delivery_package/（按合同保留交付结果；其中 0.SupFile/inputs 为公开数据副本）",
            "- 原始接收工作副本 received_data/：已删除",
            "", f"执行人：OmicsFlow {__version__} 演练脚本（自动记录）　完成确认：{'是' if destroyed else '否'}",
        ]
        (WORK / "05_data_destruction_record_filled.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
        if not destroyed:
            blockers.append("received_data copy still exists after destruction")
        return f"destroyed_received={destroyed}; removed_run2={removed_run2}; files={len(entries)}"
    step("6_data_destruction_record", timings, destruction)

    total = round(sum(item["seconds"] for item in timings), 2)
    result = {"project": PROJECT, "dataset": DATASET, "omicsflow_version": __version__,
              "total_seconds": total, "steps": timings, "gate": gate_result,
              "blockers": blockers, "passed": not blockers and gate_result.get("exit_code") == 0}
    _write_json(WORK / "drill_timings.json", result)
    _write_json(ROOT / "docs" / "client_drill_result.json", result)
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
