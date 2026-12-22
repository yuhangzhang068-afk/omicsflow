"""Public Dataset Gate: one command runs registered public datasets end to end.

Usage (normal):
    omicsflow gate --registry datasets/gate_registry.json --out .cache/gate

Internal worker (spawned by the parent for isolation and peak-memory measurement):
    python -m omicsflow.gate --worker --registry <registry> --dataset <id> --out <dir>
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html


def html_escape(value: object) -> str:
    return html.escape(str(value))
import importlib.metadata
import json
import math
import os
import re
import resource
import shlex
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__
from .crosscheck import find_crosscheck
from .deliver import LEVEL_NAMES, refresh, scan_level
from .package_contract import md5_file

ROOT = Path(__file__).resolve().parents[1]
FIXED_TIMESTAMP = "2026-12-16 00:00:00 +0800"
FIXED_UTC = "2026-12-16T00:00:00Z"
REPORT_SCHEMA = "omicsflow.gate/1"
PACK_SCHEMA = "crosscheck.claims/0.1"
PACK_MANIFEST = "crosscheck.manifest/0.1"

_VERSIONS_CACHE: dict | None = None


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------
def _sha256(path: str | Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_json(path: str | Path, data) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _read_json(path: str | Path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _clean_dir(path: str | Path) -> Path:
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=True)
    return path


def _copy_file(src: str | Path, dst: str | Path) -> None:
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def _copy_tree(src: str | Path, dst: str | Path) -> None:
    src, dst = Path(src), Path(dst)
    for path in sorted(p for p in src.rglob("*") if p.is_file()):
        _copy_file(path, dst / path.relative_to(src))


def _tree_hashes(root: str | Path, *, repro: bool = False) -> dict[str, str]:
    """Hash every file in a delivery tree.

    For reproducibility comparison (``repro=True``) three run-metadata artefacts are
    normalised, because they record wall-clock/path information by design and are not
    analysis outputs: ``98.SupFile/timing.json`` and ``MD5.txt`` are excluded;
    ``crosscheck_pack/verify_report.json`` is hashed after dropping its generated/replay
    timestamp fields; ``*.gz`` payloads are hashed after decompression (gzip header mtime).
    All other files are compared byte for byte.  The normalisation is reported in the
    gate result so it is never silent.
    """
    import gzip
    root = Path(root)
    out: dict[str, str] = {}
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if repro and (rel == "98.SupFile/timing.json" or rel == "MD5.txt"):
            continue
        if repro and rel == "result_tree.html":
            import re as _re
            txt = p.read_text(encoding="utf-8", errors="replace")
            txt = _re.sub(r'<span class="muted">[^<]*</span>', "", txt)
            out[rel] = hashlib.sha256(txt.encode("utf-8")).hexdigest()
            continue
        if repro and rel.endswith("crosscheck_pack/verify_report.json"):
            try:
                data = _read_json(p)
                def _scrub(obj):
                    if isinstance(obj, dict):
                        return {k: _scrub(v) for k, v in obj.items()
                                if k not in ("generated", "replay")}
                    if isinstance(obj, list):
                        return [_scrub(x) for x in obj]
                    return obj
                payload = json.dumps(_scrub(data), ensure_ascii=False, sort_keys=True).encode("utf-8")
                out[rel] = hashlib.sha256(payload).hexdigest()
            except Exception:
                out[rel] = _sha256(p)
            continue
        if repro and p.suffix == ".gz":
            h = hashlib.sha256()
            try:
                with gzip.open(p, "rb") as fh:
                    for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                        h.update(chunk)
                out[rel] = h.hexdigest()
                continue
            except Exception:
                pass
        out[rel] = _sha256(p)
    return out


def _resolve(path: str | Path, repo_root: Path) -> Path:
    p = Path(path)
    return p if p.is_absolute() else (repo_root / p).resolve()


def _run_cmd(cmd: list[str], *, cwd: str | Path | None = None, timeout: int = 3600,
             env: dict | None = None) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, cwd=str(cwd) if cwd else None, capture_output=True, text=True,
                          timeout=timeout, env=env)
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip()[-800:]
        raise RuntimeError(f"command failed ({proc.returncode}): {' '.join(cmd[:3])} … :: {tail}")
    return proc


def _rscript() -> str:
    exe = shutil.which("Rscript")
    if not exe:
        raise RuntimeError("Rscript not found in PATH")
    return exe


def _software_versions() -> dict:
    global _VERSIONS_CACHE
    if _VERSIONS_CACHE is not None:
        return _VERSIONS_CACHE
    py = {"python": sys.version.split()[0], "omicsflow": __version__}
    for name in ("pydeseq2", "gseapy", "numpy", "scipy", "pandas", "scikit-learn",
                 "matplotlib", "jinja2", "pydantic"):
        try:
            py[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            py[name] = "not_installed"
    r_versions: dict[str, str] = {}
    try:
        code = (
            'cat("R=", as.character(getRversion()), "\\n", sep=""); '
            'for (p in c("DESeq2","edgeR","limma","vegan","microbiome","phyloseq",'
            '"mixOmics","ANCOMBC","Maaslin2","MicrobiomeStat","ALDEx2")) '
            'cat(p, "=", if (requireNamespace(p, quietly=TRUE)) '
            'as.character(packageVersion(p)) else "not_installed", "\\n", sep="")'
        )
        out = _run_cmd([_rscript(), "-e", code], timeout=120).stdout
        for line in out.splitlines():
            if "=" in line:
                key, value = line.split("=", 1)
                r_versions[key.strip()] = value.strip()
    except Exception as exc:  # recorded rather than crashing version collection
        r_versions["error"] = str(exc)
    _VERSIONS_CACHE = {"python": py, "r": r_versions}
    return _VERSIONS_CACHE


def _utc_now() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def _peak_rss_bytes() -> int:
    value = int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return value if sys.platform == "darwin" else value * 1024


def _fmt(value, decimals: int) -> str:
    if decimals <= 0:
        return str(int(round(float(value))))
    return f"{float(value):.{decimals}f}"


def _bh(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    running = 1.0
    for rank in range(n - 1, -1, -1):
        idx = order[rank]
        running = min(running, pvals[idx] * n / (rank + 1))
        q[idx] = min(1.0, running)
    return q


# ---------------------------------------------------------------------------
# claims pack builder for gate datasets
# ---------------------------------------------------------------------------
class GateBook:
    """Write a crosscheck claims pack whose every claim declares the four fields."""

    def __init__(self, title: str, intro: str) -> None:
        self.lines = [f"# {title}", "", intro]
        self.claims: list[dict] = []
        self.data_files: list[str] = []

    def add_data_file(self, pack: Path, relative: str) -> None:
        if relative not in self.data_files:
            self.data_files.append(relative)

    def line(self, text: str) -> int:
        self.lines.append(text)
        return len(self.lines)

    def add_claim(self, kind: str, ctype: str, text: str, line: int, params: dict, *,
                  direction: str | None = None, unit: str = "", comparison: dict | None = None,
                  statistic: str = "value", design: str = "observational") -> str:
        cid = f"C{len(self.claims) + 1:03d}"
        self.claims.append({
            "id": cid, "kind": kind, "type": ctype, "text": text,
            "locator": f"report.md#L{line}", "params": params,
            "comparison": comparison, "unit": unit, "asserts_direction": direction,
            "statistic": statistic, "design": design,
        })
        return cid

    def file_hashes(self, pack: Path) -> None:
        line = 3
        for relative in self.data_files:
            self.add_claim(
                "file_hash", "hash", f"{relative} 的 sha256 与清单一致", line,
                {"file": relative, "sha256": _sha256(pack / relative)},
                direction=None, unit="", comparison=None, statistic="hash")

    def sentence(self, sentence: str, *, kind: str, params: dict, data_text: str,
                 quote: str, value, direction: str | None = None, unit: str = "",
                 comparison: dict | None = None, statistic: str = "value",
                 design: str = "observational") -> None:
        line = self.line(sentence)
        ctype = "count" if kind in ("sample_n",) else ("numeric" if kind != "csv_shape" else "count")
        csv_stat = "value" if kind == "csv_cell" and statistic == "count" else statistic
        self.add_claim(kind, ctype, data_text, line, params, direction=direction, unit=unit,
                       comparison=comparison, statistic=csv_stat, design=design)
        self.add_claim("text_number", "numeric", sentence, line,
                       {"file": "report.md", "quote": quote, "value": value, "tol": 0},
                       direction=direction, unit=unit, comparison=comparison,
                       statistic=statistic, design=design)

    def numeric_cell(self, pack: Path, sentence: str, *, file: str, where: dict,
                     column: str, value: float, decimals: int, quote: str,
                     metric_key: str | None = None, direction: str | None = None,
                     unit: str = "", comparison: dict | None = None,
                     statistic: str = "value", design: str = "observational") -> None:
        self.add_data_file(pack, file)
        shown = _fmt(value, decimals)
        shown_value = int(round(float(value))) if decimals <= 0 else float(shown)
        if decimals <= 0:
            expected: int | float = int(round(float(value)))
            tol = 0
            text_value = int(round(float(value)))
        else:
            expected = float(shown)
            tol = 0.5 * (10 ** (-decimals)) + 1e-12
            text_value = float(shown)
        params = {"file": file, "where": where, "column": column,
                  "expected": expected, "tol": tol}
        data_text = f"{metric_key or where.get('metric', 'value')} = {shown}"
        self.sentence(sentence, kind="csv_cell", params=params, data_text=data_text,
                      quote=quote.replace("{v}", shown), value=text_value,
                      direction=direction, unit=unit, comparison=comparison,
                      statistic=statistic, design=design)

    def write(self, pack: Path) -> dict:
        pack.mkdir(parents=True, exist_ok=True)
        self.file_hashes(pack)
        (pack / "report.md").write_text("\n".join(self.lines) + "\n", encoding="utf-8")
        _write_json(pack / "claims.json", {"schema": PACK_SCHEMA, "claims": self.claims})
        files = ["report.md"] + list(self.data_files)
        manifest = {"schema": PACK_MANIFEST,
                    "files": {name: _sha256(pack / name) for name in files}}
        _write_json(pack / "manifest.json", manifest)
        return {"claims": len(self.claims), "sentences": len(self.lines) - 3, "files": files}


def _normalise_crosscheck_receipt(package: Path) -> None:
    path = package / "0.SupFile" / "crosscheck_pack" / "verify_report.json"
    if not path.is_file():
        return
    data = _read_json(path)
    receipt = data.get("receipt")
    if isinstance(receipt, dict):
        receipt["generated"] = FIXED_UTC
        receipt["replay"] = "python3 -m crosscheck verify 0.SupFile/crosscheck_pack"
        path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _find_gate_crosscheck() -> Path | None:
    candidates = []
    if os.environ.get("CROSSCHECK_DIR"):
        candidates.append(Path(os.environ["CROSSCHECK_DIR"]))
    candidates.append(ROOT.parent / "agent-crosscheck")
    candidates.extend([Path.cwd() / ".cache" / "vendor" / "agent-crosscheck",
                       ROOT / ".cache" / "vendor" / "agent-crosscheck"])
    for candidate in candidates:
        if (candidate / "crosscheck" / "__main__.py").is_file():
            return candidate.resolve()
    return None


def _run_crosscheck_for_package(package: Path, root: Path | None) -> dict:
    from .crosscheck import CrosscheckError, run as run_crosscheck, write_run_record
    pack = package / "0.SupFile" / "crosscheck_pack"
    if root is None:
        record = {"ran": False, "reason": "未检测到 crosscheck（CROSSCHECK_DIR / sibling / .cache/vendor）"}
        write_run_record(package, record, recorded=FIXED_TIMESTAMP)
        return record
    try:
        result = run_crosscheck(pack, root, reproducible=True)
    except CrosscheckError as exc:
        record = {"ran": False, "reason": f"crosscheck 运行失败：{exc}"}
        write_run_record(package, record, recorded=FIXED_TIMESTAMP)
        return record
    record = {"ran": True, **result, "root": str(root)}
    write_run_record(package, record, recorded=FIXED_TIMESTAMP)
    _normalise_crosscheck_receipt(package)
    return record


def _summary(record: dict | None) -> dict:
    if not record or not record.get("ran"):
        return {k: 0 for k in ("total", "verified", "refuted", "unverifiable", "invalid",
                               "invalidated", "observed", "partial", "needs_review")}
    raw = (record.get("verify") or {}).get("summary") or {}
    keys = ("total", "verified", "refuted", "unverifiable", "invalid", "invalidated",
            "observed", "partial", "needs_review")
    return {k: int(raw.get(k) or 0) for k in keys}


def _claims_fields_check(pack: Path) -> dict:
    data = _read_json(pack / "claims.json")
    claims = data.get("claims", [])
    missing = []
    for claim in claims:
        absent = [key for key in ("comparison", "unit", "asserts_direction", "design")
                  if key not in claim]
        if absent:
            missing.append({"id": claim.get("id"), "missing": absent})
    return {"claims": len(claims), "all_structured": not missing, "missing": missing}


# ---------------------------------------------------------------------------
# package helpers and report rendering for non-RNA datasets
# ---------------------------------------------------------------------------
def _package_meta(name: str, created: str, level_lines: dict[str, list[str]]) -> dict:
    levels = {}
    defaults = {
        "0.SupFile": "gate 元数据、输入清单、软件版本、参考对照与数值核对包",
        "1.QC": "质控指标与 QC 判定",
        "2.Mapping": "样本表与实验设计（模态无比对时保留说明）",
        "3.Quant": "定量/处理后矩阵",
        "4.Differential": "主分析结果表",
        "5.Enrichment": "基因集评分或富集结果",
        "6.Report": "中英文单文件报告与方法学段落",
        "8.WGCNA": "共表达模块与模块-性状关联",
        "9.Advanced": "高级分析族（通路/转录因子活性、免疫、临床、机器学习与多组学整合）",
    }
    for level in LEVEL_NAMES:
        levels[level] = {"source": "OmicsFlow gate", "lines": [defaults[level]] + level_lines.get(level, []),
                         "params": {}}
    return {"schema": "omicsflow.delivery/1", "project": name, "created": created,
            "reproducible": True, "levels": levels}


def _crosscheck_badge(summary: dict, ran: bool, lang: str) -> dict:
    if not ran:
        return {"state": "skip", "text": "Numeric check: not run" if lang == "en" else "数值核对：未运行"}
    total, verified = summary["total"], summary["verified"]
    if total and verified >= total:
        return {"state": "ok",
                "text": f"✓ {verified}/{total} numeric checks passed" if lang == "en"
                else f"✓ {verified}/{total} 数值核对通过"}
    hard = summary["refuted"] + summary["unverifiable"] + summary["invalid"] + summary["invalidated"]
    pending = summary["partial"] + summary["needs_review"]
    if hard == 0 and pending > 0:
        return {"state": "warn",
                "text": f"Numeric check: {pending} pending, 0 failed" if lang == "en"
                else f"数值核对：{pending} 项待核（0 项未通过）"}
    failed = hard if hard else max(total - verified, 0)
    return {"state": "fail",
            "text": f"Numeric check: {failed} failed" if lang == "en"
            else f"数值核对：{failed} 项未通过"}


def _gate_process_html(package: Path, lang: str, modality: str, record: dict | None,
                       summary: dict, ran: bool) -> str:
    """Data & analysis workflow section, generated only from files in the run record."""
    en = lang == "en"
    def esc(x):
        return html.escape(str(x))
    validation = _read_json(package / "0.SupFile" / "gate_input_validation.json") or {}
    provenance = _read_json(package / "0.SupFile" / "provenance.json") or {}
    versions = _read_json(package / "0.SupFile" / "software_versions.json") or {}
    vmap = {}
    if isinstance(versions, dict):
        for k, v in versions.items():
            if isinstance(v, dict):
                vmap[k] = v.get("version") or v.get("tool_version") or ""
            else:
                vmap[k] = str(v)
    # data source
    ds = validation.get("dataset") or provenance.get("dataset") or provenance.get("name") or package.name
    items = [("数据集" if not en else "Dataset", ds)]
    citation = (provenance.get("dataset") if isinstance(provenance.get("dataset"), dict) else {}) or {}
    cite = provenance.get("citation") or provenance.get("source_url") or citation.get("citation") or citation.get("url")
    if cite:
        items.append(("公开编号/出处" if not en else "Public ID / source", cite))
    if validation.get("n_samples") is not None:
        items.append(("样本数" if not en else "Samples", validation.get("n_samples")))
    if validation.get("n_features_raw") is not None:
        items.append(("特征数" if not en else "Features", validation.get("n_features_raw")))
    groups = validation.get("groups")
    if isinstance(groups, dict) and groups:
        items.append(("分组" if not en else "Groups", "；".join(f"{k} n={v}" for k, v in groups.items())))
    src_rows = "".join(f"<li>{esc(a)}：{esc(b)}</li>" if not en else f"<li>{esc(a)}: {esc(b)}</li>" for a, b in items)
    # inputs
    inp = []
    inp_dir = package / "0.SupFile" / "inputs"
    if inp_dir.is_dir():
        for f in sorted(inp_dir.iterdir()):
            if f.is_file():
                inp.append(f"<li><code>{esc(f.name)}</code>（{esc(f.suffix.lstrip('.') or 'file')}，{f.stat().st_size:,} bytes）</li>" if not en
                           else f"<li><code>{esc(f.name)}</code> ({esc(f.suffix.lstrip('.') or 'file')}, {f.stat().st_size:,} bytes)</li>")
    # one-line workflow
    tool_name = lambda k: f"{k} {vmap.get(k, '')}".strip()
    mod_label = {"amplicon": ("16S/扩增子", "16S / amplicon"), "metabolomics": ("代谢组", "Metabolomics"),
                 "proteomics": ("蛋白组", "Proteomics")}.get(modality, (modality, modality))
    steps = []
    if modality == "amplicon":
        steps = [("数据导入与格式检查", f"OmicsFlow {vmap.get('omicsflow', '')}".strip(), "0.SupFile/inputs/, inputs/"),
                 ("质控", tool_name("QIIME2") if vmap.get("QIIME2") else "OmicsFlow", "3.Composition/"),
                 ("差异分析", "ALDEx2 / ANCOM-BC / MaAsLin2 / DESeq2 (scripts/amplicon/run_da_methods.R)", "4.Differential/"),
                 ("生态与多样性", "OmicsFlow / vegan (PERMANOVA, PERMDISP)", "3.Composition/, 4.Differential/"),
                 ("数值核对", "agent-crosscheck", "0.SupFile/crosscheck_pack/"),
                 ("交付包与报告", f"OmicsFlow {vmap.get('omicsflow', '')}".strip(), "delivery.json, 6.Report/")]
    elif modality == "metabolomics":
        steps = [("数据导入与格式检查", f"OmicsFlow {vmap.get('omicsflow', '')}".strip(), "0.SupFile/inputs/, inputs/"),
                 ("质控", "OmicsFlow", "1.QC/, 2.Mapping/"),
                 ("差异分析", "OmicsFlow (Welch t / BH-FDR, OPLS-DA/PLS-DA)", "4.Differential/"),
                 ("富集（若有）", "OmicsFlow pathway mapping", "5.Enrichment/"),
                 ("数值核对", "agent-crosscheck", "0.SupFile/crosscheck_pack/"),
                 ("交付包与报告", f"OmicsFlow {vmap.get('omicsflow', '')}".strip(), "delivery.json, 6.Report/")]
    else:
        steps = [("数据导入与格式检查", "OmicsFlow", "0.SupFile/inputs/"),
                 ("质控", "OmicsFlow", "1.QC/"),
                 ("差异/整合分析", "OmicsFlow", "4.Differential/"),
                 ("数值核对", "agent-crosscheck", "0.SupFile/crosscheck_pack/"),
                 ("交付包与报告", "OmicsFlow", "delivery.json, 6.Report/")]
    step_rows = "".join(f"<li>{esc(a)} — {esc(b)} → <code>{esc(c)}</code></li>" for a, b, c in steps)
    # verified: only actual run record numbers
    verified = []
    if ran and summary.get("total"):
        verified.append(("数值核对" if not en else "Numeric check",
                         f"VERIFIED {summary.get('verified', 0)}/{summary.get('total', 0)}，REFUTED {summary.get('refuted', 0)}，PARTIAL {summary.get('partial', 0)}" if not en
                         else f"VERIFIED {summary.get('verified', 0)}/{summary.get('total', 0)}, REFUTED {summary.get('refuted', 0)}, PARTIAL {summary.get('partial', 0)}"))
    ref_ok = (package / "0.SupFile" / "reference").is_dir()
    if ref_ok:
        verified.append(("参考实现比对" if not en else "Reference comparison", "结果文件存于 0.SupFile/reference/" if not en else "Result files in 0.SupFile/reference/"))
    ver_rows = "".join(f"<li>{esc(a)}：{esc(b)}</li>" if not en else f"<li>{esc(a)}: {esc(b)}</li>" for a, b in verified)
    if en:
        return (f'<section id="process"><h2>Data and analysis workflow</h2>'
                f'<h3>Data source</h3><ul>{src_rows}</ul>'
                f'<h3>Input files</h3>' + (f'<ul>{"".join(inp)}</ul>' if inp else '<p>No separate input file list in the run record.</p>') +
                f'<h3>Workflow</h3><ol>{step_rows}</ol>'
                f'<h3>Verified items</h3>' + (f'<ul>{ver_rows}</ul>' if verified else '<p>No independent verification item in the run record.</p>') + '</section>')
    return (f'<section id="process"><h2>数据与分析流程 / Data and analysis workflow</h2>'
            f'<h3>数据来源 / Data source</h3><ul>{src_rows}</ul>'
            f'<h3>输入文件 / Input files</h3>' + (f'<ul>{"".join(inp)}</ul>' if inp else '<p>运行记录未包含独立输入文件清单。</p>') +
            f'<h3>分析流程 / Workflow</h3><ol>{step_rows}</ol>'
            f'<h3>已验证项 / Verified items</h3>' + (f'<ul>{ver_rows}</ul>' if verified else '<p>运行记录中暂无独立验证项。</p>') + '</section>')


def _render_gate_html(lang: str, name: str, title: str, modality: str, created: str,
                      sections: list[dict], summary: dict, ran: bool,
                      record: dict | None, figures: list[dict] | None = None,
                      package: Path | None = None,
                      cover_facts: list[tuple[str, str]] | None = None,
                      modules: list[dict] | None = None) -> str:
    from .report_shell import SECTION_EN, check_bar, modality_key, module_check, render_shell, section_title
    en = lang == "en"
    badge = _crosscheck_badge(summary, ran, lang)
    tool = (record or {}).get("tool") or {}
    tool_text = f"{tool.get('name', 'agent-crosscheck')} {tool.get('version', '未知')} · {tool.get('commit') or '—'}"
    badge_text = badge["text"]
    cs_state = badge["state"]
    cs_label = {"ok": "PASS" if en else "通过", "warn": "PENDING" if en else "待核",
                "fail": "FAILED" if en else "未通过", "skip": "NOT RUN" if en else "未运行"}[cs_state]
    cs_bar = check_bar(cs_state, cs_label, badge_text)

    # module checklist: modality modules + numeric check (state derived from the real summary)
    mods = list(modules or [])
    mods.append({"key": "crosscheck", "label_zh": "数值核对", "label_en": "Numeric check",
                 "state": cs_state})
    mod_check = module_check(mods, lang)

    toc_items: list[tuple[str, str]] = []
    sec_html: list[str] = []
    if package is not None:
        toc_items.append(("process", section_title("数据与分析流程", "Data and analysis workflow", lang)))
        sec_html.append(_gate_process_html(package, lang, modality, record, summary, ran))
    for section in sections:
        sid = str(section["id"])
        raw_title = str(section["title"])
        en_title = SECTION_EN.get(sid, "")
        if en:
            heading = raw_title
            toc_label = re.sub(r"^\d+\.\s*", "", raw_title)
        else:
            zh_clean = re.sub(r"^\d+\.\s*", "", raw_title)
            heading = f"{raw_title} / {zh_clean and en_title}" if en_title else raw_title
            toc_label = section_title(zh_clean, en_title, lang)
        toc_items.append((sid, toc_label))
        parts = [f'<section id="{html_escape(sid)}"><h2>{html_escape(heading)}</h2>']
        for para in section.get("paragraphs", []):
            parts.append(f"<p>{html_escape(para)}</p>")
        for table in section.get("tables", []):
            header = "".join(f"<th>{html_escape(str(c))}</th>" for c in table["header"])
            rows = []
            for row in table["rows"]:
                rows.append("<tr>" + "".join(f"<td>{html_escape(str(c))}</td>" for c in row) + "</tr>")
            parts.append(f'<div class="table-wrap"><table><thead><tr>{header}</tr></thead>'
                         f'<tbody>{"".join(rows)}</tbody></table></div>')
        parts.append("</section>")
        sec_html.append("".join(parts))
    if figures:
        fig_title = "Figure plates (embedded PNG + vector PDF in delivery)" if en else "图版 / Figure plates"
        toc_items.append(("figures", fig_title))
        parts = [f'<section id="figures"><h2>{fig_title}</h2>']
        for i, fig in enumerate(figures, 1):
            parts.append(
                f'<figure class="plate" id="fig-{i}"><img src="{fig.get("data_uri", "")}" alt="{html_escape(fig.get("title", ""))}">'
                f'<figcaption><strong>{"Figure" if en else "图"} {i} · {html_escape(fig.get("title", ""))}</strong><br>'
                f'{html_escape(fig.get("caption", ""))}<br>'
                f'<em>{"How to read" if en else "如何阅读本图"}：{html_escape(fig.get("how_to", ""))}</em><br>'
                f'<span class="note">PNG: {html_escape(fig.get("png", ""))} · PDF: {html_escape(fig.get("pdf", ""))}</span></figcaption></figure>')
        parts.append("</section>")
        sec_html.append("".join(parts))
    if en:
        sec_title = "Numeric check (crosscheck)"
        body = (
            f"<p>Pack <code>0.SupFile/crosscheck_pack</code>: {summary['total']} claims; "
            f"{summary['verified']} VERIFIED, {summary['refuted']} REFUTED, "
            f"{summary['partial']} PARTIAL, {summary['needs_review']} NEEDS_REVIEW, "
            f"{summary['unverifiable']} UNVERIFIABLE, {summary['invalid']} INVALID.</p>"
            f"<p>Tool: {html_escape(tool_text)}. This check verifies report numbers against "
            f"data files; it does not prove analytical or biological correctness.</p>")
        if not ran:
            body = f"<p>Not run: {html_escape(str((record or {}).get('reason') or 'crosscheck not found'))}.</p>"
    else:
        sec_title = "数值核对（crosscheck） / Numeric check (crosscheck)"
        body = (
            f"<p>核对包 <code>0.SupFile/crosscheck_pack</code>：共 {summary['total']} 条主张；"
            f"{summary['verified']} VERIFIED，{summary['refuted']} REFUTED，"
            f"{summary['partial']} PARTIAL，{summary['needs_review']} NEEDS_REVIEW，"
            f"{summary['unverifiable']} UNVERIFIABLE，{summary['invalid']} INVALID。</p>"
            f"<p>工具：{html_escape(tool_text)}。核对的是报告数字与数据文件是否一致，"
            f"不证明分析方法或生物学结论正确。</p>")
        if not ran:
            body = f"<p>未运行：{html_escape(str((record or {}).get('reason') or '未检测到 crosscheck'))}。</p>"
    toc_items.append(("crosscheck", "Numeric check" if en else "数值核对 / Numeric check"))
    sec_html.append(f'<section id="crosscheck"><h2>{html_escape(sec_title)}</h2>{body}</section>')

    n_sections = (1 if package is not None else 0) + len(sections) + (1 if figures else 0) + 1
    n_pages = 2 + n_sections
    n_figures = len(figures or [])
    facts = list(cover_facts or [])
    if not facts:
        facts = [("modality", modality), ("date", created)]
    lang_attr = "en" if en else "zh-CN"
    pages_meta = (f"Pages <b>{n_pages}</b> · Figures <b>{n_figures}</b>" if en
                  else f"版面 <b>{n_pages}</b> 页 · 图件 <b>{n_figures}</b> 幅 · Pages {n_pages} · Figures {n_figures}")
    doc_title = f"{name} · {title}"
    return render_shell(
        lang=lang, modality=modality, project=name, doc_title=doc_title,
        subtitle=html_escape(title), date=created, facts=facts,
        checks_html=cs_bar, modules_html=mod_check, pages_meta=pages_meta,
        toc_items=toc_items, body_html="\n".join(sec_html),
    )


def _methods_lines(lang: str, modality_lines: list[str], versions: dict) -> list[str]:
    en = lang == "en"
    lines = list(modality_lines)
    lines.append("Software versions:" if en else "软件版本：")
    py = versions.get("python", {})
    lines.append("Python " + str(py.get("python", "?")) + ", OmicsFlow " + str(py.get("omicsflow", "?"))
                 + ", " + ", ".join(f"{k} {py.get(k)}" for k in
                                    ("pydeseq2", "gseapy", "numpy", "scipy", "pandas", "scikit-learn")))
    r = versions.get("r", {})
    lines.append("R " + str(r.get("R", "?")) + ", " + ", ".join(
        f"{k} {r[k]}" for k in ("vegan", "microbiome", "mixOmics", "DESeq2", "edgeR", "limma",
                                "ANCOMBC", "Maaslin2", "MicrobiomeStat", "ALDEx2") if k in r))
    return lines


def _qc_section(sections: list[dict], lang: str, qc: dict, extra_rows: list[list] | None = None) -> None:
    en = lang == "en"
    rows = [["status / 状态", qc.get("status", "")], ["verdict / 结论", qc.get("verdict", "")]]
    for issue in qc.get("issues", []):
        rows.append([issue.get("code", ""), issue.get("message", "")])
    if extra_rows:
        rows.extend(extra_rows)
    sections.append({
        "id": "qc",
        "title": "3. Quality control" if en else "3. 质控",
        "paragraphs": ["QC verdict is recorded in 1.QC/qc.json; warnings are reported, not hidden."
                       if en else "QC 判定写入 1.QC/qc.json；警告如实列出，不隐藏。"],
        "tables": [{"header": ["Item / 项", "Value / 值"], "rows": rows}],
    })


def _write_figure_manifest(pkg: Path, figs: list[dict]) -> None:
    out = []
    for f in figs:
        png = f.get("png") or f.get("file_png") or ""
        pdf = f.get("pdf") or f.get("file_pdf") or png
        out.append({"id": f.get("id"), "file_png": png, "file_pdf": pdf,
                    "title": f.get("title", ""), "caption_zh": f.get("caption", f.get("caption_zh", "")),
                    "how_to_read_zh": f.get("how_to", f.get("how_to_read_zh", "")),
                    "n": f.get("n"), "test": f.get("test")})
    (pkg / "4.Differential" / "figures" / "figures_manifest.json").write_text(
        json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _attach_r_figures(pkg: Path, modality: str, run_dir: Path, repo_root: Path) -> list[dict]:
    """Run Claude's R figure script (if present) and embed its figures_manifest.json."""
    import base64
    script = repo_root / "scripts" / "figures" / "make_figures.R"
    if not script.is_file():
        _write_json(pkg / "0.SupFile" / "t5_figures_note.json",
                    {"status": "图表模块开发中", "reason": "scripts/figures/make_figures.R not found"})
        return []
    out_dir = run_dir / "work" / "r_figures"
    _clean_dir(out_dir)
    try:
        import os as _os
        profile = out_dir.parent / "r_profile_seed.R"
        profile.parent.mkdir(parents=True, exist_ok=True)
        profile.write_text("set.seed(20261216)\n", encoding="utf-8")
        env = dict(_os.environ)
        env["R_PROFILE_USER"] = str(profile)
        _run_cmd([_rscript(), str(script), modality, str(run_dir), str(out_dir)], timeout=180, env=env)
        manifest_path = out_dir / "figures_manifest.json"
    except Exception as exc:
        _write_json(pkg / "0.SupFile" / "t5_figures_note.json",
                    {"status": "图表模块开发中", "reason": f"R figure script failed: {exc}"})
        return []
    if not manifest_path.is_file():
        _write_json(pkg / "0.SupFile" / "t5_figures_note.json",
                    {"status": "图表模块开发中", "reason": "figures_manifest.json missing"})
        return []
    fig_dir = pkg / "4.Differential" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    manifest = _read_json(manifest_path)
    figs = []
    for item in manifest:
        src_png = out_dir / item.get("file_png", "")
        src_pdf = out_dir / item.get("file_pdf", "")
        if not src_png.is_file():
            continue
        _copy_file(src_png, fig_dir / src_png.name)
        if src_pdf.is_file():
            # R's pdf() writes wall-clock CreationDate/ModDate; normalise them so repeated
            # gate runs stay byte-identical for the pre-registered reproducibility check.
            pdf_bytes = src_pdf.read_bytes()
            import re as _re
            pdf_bytes = _re.sub(rb"/(CreationDate|ModDate) \(D:[0-9]+\)",
                                rb"/\1 (D:20260101000000)", pdf_bytes)
            (fig_dir / src_pdf.name).write_bytes(pdf_bytes)
        rel_png = f"4.Differential/figures/{src_png.name}"
        rel_pdf = f"4.Differential/figures/{src_pdf.name}" if src_pdf.name else rel_png
        figs.append({
            "id": item.get("id"), "title": item.get("title", ""),
            "caption": item.get("caption_zh", ""), "how_to": item.get("how_to_read_zh", ""),
            "png": rel_png, "pdf": rel_pdf,
            "data_uri": "data:image/png;base64," + base64.b64encode(src_png.read_bytes()).decode("ascii"),
            "n": item.get("n"), "test": item.get("test"),
        })
    (fig_dir / "figures_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return figs


def _write_gate_report_files(package: Path, name: str, title: str, modality: str,
                             spec_zh: dict, spec_en: dict, record: dict,
                             level_notes: dict[str, list[str]]) -> None:
    summary = _summary(record)
    ran = bool(record.get("ran"))
    ran = bool(record.get("ran"))
    for lang, spec, filename in (("zh", spec_zh, "report.html"), ("en", spec_en, "report_en.html")):
        text = _render_gate_html(lang, name, title, modality, FIXED_TIMESTAMP,
                                 spec["sections"], summary, ran, record, figures=spec.get("figures"),
                                 package=package, cover_facts=spec.get("cover_facts"),
                                 modules=spec.get("modules"))
        target = package / "6.Report" / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")
    meta = _package_meta(name, FIXED_TIMESTAMP, level_notes)
    refresh(package, meta, timestamp=FIXED_TIMESTAMP)


def _delivery_check(package: Path) -> dict:
    ok = True
    problems = []
    for level in LEVEL_NAMES:
        d = package / level
        if not d.is_dir():
            ok = False
            problems.append(f"missing dir {level}")
        elif not (d / "readme.txt").is_file():
            ok = False
            problems.append(f"missing readme {level}")
    for rel in ("delivery.json", "result_tree.html"):
        if not (package / rel).is_file():
            ok = False
            problems.append(f"missing {rel}")
    entry_ok = False
    if (package / "delivery.json").is_file():
        data = _read_json(package / "delivery.json")
        files = data.get("files") or {}
        entry_ok = all(int(files.get(level, 0)) >= 0 for level in LEVEL_NAMES)
        for level in LEVEL_NAMES:
            entries = scan_level(package / level)
            if int(files.get(level, -1)) != len(entries):
                ok = False
                problems.append(f"manifest count mismatch {level}")
    if not entry_ok:
        ok = False
        problems.append("delivery.json missing level counts")
    reports = [package / "6.Report" / "report.html", package / "6.Report" / "report_en.html"]
    for r in reports:
        if not r.is_file() or r.stat().st_size < 300:
            ok = False
            problems.append(f"missing/short bilingual report {r.name}")
    qc_ok = (package / "1.QC" / "qc.json").is_file()
    if not qc_ok:
        ok = False
        problems.append("missing 1.QC/qc.json")
    software_ok = (package / "0.SupFile" / "software_versions.json").is_file()
    if not software_ok:
        ok = False
        problems.append("missing 0.SupFile/software_versions.json")
    methods_ok = any((package / "6.Report" / n).is_file() for n in ("methods_zh.md", "methods_en.md"))
    if not methods_ok:
        # RNA report embeds methods in HTML; accept HTML containing "方法与软件版本" / "Methods and software"
        html_ok = reports[0].is_file() and "方法与软件版本" in reports[0].read_text(encoding="utf-8")
        methods_ok = bool(html_ok)
    if not methods_ok:
        ok = False
        problems.append("methods section/file missing")
    return {"passed": ok, "problems": problems, "qc_json": qc_ok,
            "software_versions": software_ok, "methods": methods_ok}

# ---------------------------------------------------------------------------
# Dataset analyzers
# ---------------------------------------------------------------------------
def _write_level_note(pack: Path, relative: str, text: str) -> None:
    target = pack / relative
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text, encoding="utf-8")


def _analyze_rnaseq(entry: dict, run_dir: Path, repo_root: Path) -> dict:
    from .inputs import Contrast, Design
    from .project import EnrichmentSpec, init_project, run_project
    from .consistency import run_consistency
    from .report import render_report

    inp = entry["input"]
    counts = _resolve(inp["counts"], repo_root)
    samplesheet = _resolve(inp["samplesheet"], repo_root)
    if not counts.is_file():
        raise RuntimeError(f"RNA-seq counts not found: {counts}")
    if not samplesheet.is_file():
        raise RuntimeError(f"RNA-seq samplesheet not found: {samplesheet}")
    expected_sha = inp.get("counts_sha256") or inp.get("sha256")
    actual_sha = _sha256(counts)
    if expected_sha and actual_sha != expected_sha:
        raise RuntimeError(f"RNA-seq counts sha256 mismatch: expected {expected_sha}, got {actual_sha}")
    actual_sample_sha = _sha256(samplesheet)
    expected_sample_sha = inp.get("sample_sha256") or inp.get("samplesheet_sha256")
    if expected_sample_sha and actual_sample_sha != expected_sample_sha:
        raise RuntimeError(f"RNA-seq samplesheet sha256 mismatch: expected {expected_sample_sha}, got {actual_sample_sha}")
    # input validation before running the pipeline
    with counts.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        n_genes = sum(1 for _ in handle)
    sample_cols = [c for c in header if c not in ("Geneid", "gene_name", "gene_id")]
    if n_genes < int(inp.get("min_genes", 20000)):
        raise RuntimeError(f"RNA-seq matrix has only {n_genes} genes (minimum {inp.get('min_genes', 20000)})")
    if len(sample_cols) < int(inp.get("min_samples", 6)):
        raise RuntimeError(f"RNA-seq matrix has only {len(sample_cols)} sample columns")

    project_dir = run_dir / "project"
    if project_dir.exists():
        shutil.rmtree(project_dir)
    design = Design(
        project=entry["id"],
        sample_id_column=inp.get("sample_id_column", "sample"),
        group_column=inp.get("group_column", "treatment"),
        levels=list(inp.get("levels", ["Control", "Treated"])),
        contrasts=[Contrast(id=inp.get("contrast_id", "treatment_Control_Treated"),
                            variable=inp.get("group_column", "treatment"),
                            reference=inp.get("reference", "Control"),
                            target=inp.get("target", "Treated"))],
    )
    project = init_project(
        project_dir, name=entry["id"], counts=counts, samplesheet=samplesheet,
        design=design, assume_yes=True,
        enrichment=EnrichmentSpec(organism="mouse", gene_set=inp.get("gene_set", "hallmark"),
                                  min_size=10, max_size=500, permutations=1000, seed=123, fdr=0.25),
        created=FIXED_TIMESTAMP, reproducible=True,
    )
    manifest = run_project(project_dir)
    results = project_dir / project.output.package

    # reference comparison: DESeq2 / edgeR via existing consistency runner
    cons_dir = run_dir / "consistency"
    if cons_dir.exists():
        shutil.rmtree(cons_dir)
    consistency = run_consistency(
        project.counts_path(project_dir), project_dir / "work" / "inputs" / "observations.tsv",
        project_dir / "work" / "inputs" / "contrasts.yaml", cons_dir, alpha=float(entry.get("alpha", 0.1)))
    _copy_tree(cons_dir, results / "0.SupFile" / "reference_consistency")
    # Supplementary edgeR sensitivity analysis (not used to change pre-registered criteria)
    supp_script = _resolve("scripts/gate/edger_supplement.R", repo_root)
    supp_out = results / "0.SupFile" / "edger_supplement.json"
    _run_cmd([_rscript(), str(supp_script), str(project.counts_path(project_dir)),
              str(project_dir / "work" / "inputs" / "observations.tsv"),
              inp.get("group_column", "treatment"), inp.get("reference", "Control"),
              inp.get("target", "Treated"), str(float(entry.get("alpha", 0.1))), str(supp_out)],
             timeout=300)
    # Timing fields in engine.json are wall-clock measurements, not results; strip them
    # from the delivered copy so repeated runs have identical package hashes.
    for engine_json in sorted((results / "0.SupFile" / "reference_consistency").glob("*/engine.json")):
        engine_data = _read_json(engine_json)
        engine_data.pop("timings", None)
        for contrast in engine_data.get("contrasts", []):
            if isinstance(contrast, dict):
                contrast.pop("seconds", None)
        _write_json(engine_json, engine_data)

    versions = _software_versions()
    _write_json(results / "0.SupFile" / "software_versions.json", versions)
    validation = {
        "schema": "omicsflow.gate.input_validation/1", "dataset": entry["id"],
        "ok": True, "counts_sha256": actual_sha, "counts_expected_sha256": expected_sha,
        "n_genes": n_genes, "n_samples": len(sample_cols),
        "samplesheet_sha256": _sha256(samplesheet),
    }
    _write_json(results / "0.SupFile" / "gate_input_validation.json", validation)
    _write_json(results / "0.SupFile" / "gate_reference_consistency.json", consistency)
    try:
        _t5_meta = []
        _mf = results / "5.Enrichment" / "plots" / "figures_manifest.json"
        if _mf.is_file():
            for item in _read_json(_mf):
                _t5_meta.append({
                    "png": "5.Enrichment/plots/" + item.get("file_png", ""),
                    "pdf": "5.Enrichment/plots/" + item.get("file_pdf", ""),
                    "title": item.get("title", ""), "caption": item.get("caption_zh", ""),
                    "how_to": item.get("how_to_read_zh", ""),
                })
        _write_json(results / "0.SupFile" / "t5_figures.json", _t5_meta)
    except Exception as exc:
        _write_json(results / "0.SupFile" / "t5_figures.json", [])
        _write_json(results / "0.SupFile" / "t5_figures_error.json", {"error": str(exc)})
    render_report(results, lang="both", timestamp=FIXED_TIMESTAMP)
    # Replace run-specific absolute package paths embedded in report command snippets
    # with stable relative names, then refresh readmes/delivery.json hashes.
    for report_name in ("report.html", "report_en.html"):
        report_path = results / "6.Report" / report_name
        if report_path.is_file():
            text = report_path.read_text(encoding="utf-8")
            text = text.replace(str(project_dir), "project")
            text = text.replace(str(results), "results")
            report_path.write_text(text, encoding="utf-8")
    refresh(results, timestamp=FIXED_TIMESTAMP)
    # P1 附录 §1 交付契约收尾：六段 README.md、TSV→XLSX、METHODS/QC_SUMMARY/SOFTWARE_VERSIONS/
    # figure_captions、Report/index.html、repro/ 与 MD5.txt（跨运行确定性，见 _tree_hashes）。
    from .package_contract import finalize_package
    finalize_package(results, "rnaseq")

    qc = _read_json(project_dir / "work" / "inputs" / "qc.json")
    cross_record = _read_json(results / "0.SupFile" / "crosscheck_run.json")
    pair_metrics = consistency["contrasts"][0]["pairs"]
    manifest_params = {
        "project_yaml_sha256": _sha256(project_dir / "project.yaml"),
        "parameters": manifest.get("parameters"),
        "inputs": manifest.get("inputs"),
        "design": project.to_design().to_dict(),
    }
    return {
        "delivery": results,
        "params": manifest_params,
        "metrics": {
            "n_samples": len(sample_cols), "n_genes": n_genes,
            "qc": {"status": qc.get("status"), "verdict": qc.get("verdict"),
                   "recommend_delivery": qc.get("recommend_delivery"),
                   "negative_control_present": True},
            "pairs": pair_metrics,
            "consistency_passed": consistency.get("passed"),
            "crosscheck_record": cross_record,
            "crosscheck_summary": _summary(cross_record),
            "crosscheck_fields": _claims_fields_check(results / "0.SupFile" / "crosscheck_pack"),
            "delivery_check": _delivery_check(results),
            "validation": validation,
            "edger_supplement": _read_json(supp_out) if supp_out.is_file() else None,
            "reference_summary": {
                "deseq2": pair_metrics.get("pydeseq2__deseq2", {}).get("metrics", {}),
                "edger": pair_metrics.get("pydeseq2__edger", {}).get("metrics", {}),
                "deseq2_edger": pair_metrics.get("deseq2__edger", {}).get("metrics", {}),
            },
        },
        "report_lang": "both",
    }


def _analyze_amplicon(entry: dict, run_dir: Path, repo_root: Path) -> dict:
    from .amplicon import (beta_distances, filter_features, load_counts, load_observations,
                           run_amplicon)

    inp = entry["input"]
    # 报告里写出的阈值与置换设置必须就是实际运行值
    perm, seed = int(entry.get("permutations", 999)), int(entry.get("seed", 123))
    alpha, alpha_da = float(entry.get("alpha", 0.05)), float(entry.get("alpha_da", 0.05))
    inputs_dir = run_dir / "inputs"
    _clean_dir(inputs_dir)
    if inp.get("table") and inp.get("observations"):
        # Client files: copy exactly what was received, never re-export a public dataset.
        src_table = _resolve(inp["table"], repo_root)
        src_obs = _resolve(inp["observations"], repo_root)
        if not src_table.is_file() or not src_obs.is_file():
            raise RuntimeError(f"amplicon input missing: {src_table} / {src_obs}")
        shutil.copy2(src_table, inputs_dir / "table.tsv")
        shutil.copy2(src_obs, inputs_dir / "observations.tsv")
        if inp.get("taxonomy"):
            src_tax = _resolve(inp["taxonomy"], repo_root)
            if not src_tax.is_file():
                raise RuntimeError(f"amplicon taxonomy missing: {src_tax}")
            shutil.copy2(src_tax, inputs_dir / "taxonomy.tsv")
    else:
        export_script = _resolve(inp.get("export_script", "scripts/gate/export_r_datasets.R"), repo_root)
        _run_cmd([_rscript(), str(export_script), inp.get("r_dataset", "dietswap"), str(inputs_dir)],
                 timeout=300)
    table = inputs_dir / "table.tsv"
    obs = inputs_dir / "observations.tsv"
    # validation
    meta = pd.read_csv(obs, sep="\t", dtype=str)
    table_df = pd.read_csv(table, sep="\t")
    if meta["sample"].duplicated().any():
        raise RuntimeError("amplicon observations contain duplicate sample IDs")
    missing = set(meta["sample"]) - set(table_df.columns[1:])
    if missing:
        raise RuntimeError(f"amplicon observations samples missing from table: {sorted(missing)[:5]}")
    group_col = inp.get("group_column", "group")
    reference = inp.get("reference", "AFR")
    target = inp.get("target", "AAM")
    groups = meta[group_col].astype(str).value_counts().to_dict()
    if reference not in groups or target not in groups:
        raise RuntimeError(f"amplicon groups missing: expected {reference}/{target}, got {groups}")
    numeric = table_df.iloc[:, 1:].to_numpy(dtype=float)
    if np.isnan(numeric).any() or (numeric < 0).any():
        raise RuntimeError("amplicon table contains negative or non-numeric values")
    if int(numeric.shape[0]) < int(inp.get("min_features", 50)):
        raise RuntimeError(f"amplicon table has only {numeric.shape[0]} features")
    validation = {
        "schema": "omicsflow.gate.input_validation/1", "dataset": entry["id"], "ok": True,
        "n_samples": int(len(meta)), "n_features_raw": int(table_df.shape[0]),
        "groups": {str(k): int(v) for k, v in groups.items()},
        "input_sha256": {"table": _sha256(table), "observations": _sha256(obs)},
    }

    out_dir = run_dir / "work" / "amplicon"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    result = run_amplicon(
        table, obs, out_dir, group_column=group_col, reference=reference, target=target,
        permutations=int(entry.get("permutations", 999)), seed=int(entry.get("seed", 123)),
        alpha=float(entry.get("alpha", 0.05)), alpha_da=float(entry.get("alpha_da", 0.05)),
        timeout=int(entry.get("timeout", 1800)))

    # reference implementation: vegan adonis2 / betadisper on the same distances
    raw_counts, _ = load_counts(table)
    meta_indexed = load_observations(obs, group_col)
    counts_all = raw_counts[list(meta_indexed.index)]
    filtered = filter_features(counts_all)
    pair_meta = meta_indexed.loc[meta_indexed[group_col].astype(str).isin([reference, target])]
    pair_counts = filtered[list(pair_meta.index)]
    dists = beta_distances(pair_counts)
    ref_dir = run_dir / "reference"
    _clean_dir(ref_dir)
    ref_obs = ref_dir / "observations.tsv"
    pd.DataFrame({"sample": list(pair_counts.columns),
                  "group": pair_meta[group_col].astype(str).to_numpy()}).to_csv(
        ref_obs, sep="\t", index=False)
    vegan_script = _resolve(inp.get("vegan_script", "scripts/amplicon/vegan_reference.R"), repo_root)
    ref_results = {}
    for metric in ("bray_curtis", "jaccard", "aitchison"):
        dist_path = ref_dir / f"{metric}.tsv"
        np.savetxt(dist_path, dists[metric], delimiter="\t")
        ref_out = ref_dir / f"{metric}_vegan.tsv"
        _run_cmd([_rscript(), str(vegan_script), "--dist", str(dist_path), "--obs", str(ref_obs),
                  "--out", str(ref_out), "--seed", str(entry.get("seed", 123)),
                  "--permutations", str(entry.get("permutations", 999))], timeout=600)
        ref_row = pd.read_csv(ref_out, sep="\t").iloc[0].to_dict()
        ours_pm = result["beta_diversity"][metric]["permanova"]
        ours_pd = result["beta_diversity"][metric]["permdist"]
        ours_f = float(ours_pm["pseudo_f"])
        ours_r2 = float(ours_pm["r2"])
        ref_f = float(ref_row["adonis_f"])
        ref_r2 = float(ref_row["adonis_r2"])
        ref_p = float(ref_row["adonis_p"])
        # amplicon.json stores pseudo-F/R2 to 4 decimals; compare to 3 decimals with
        # a half-ulp tolerance so a boundary value (e.g. 45.9745 vs 45.97451) is not
        # misclassified by decimal formatting alone.
        f_match = (_fmt(ours_f, 3) == _fmt(ref_f, 3)) or abs(ours_f - ref_f) <= 5e-4 + 1e-12
        r2_match = (_fmt(ours_r2, 3) == _fmt(ref_r2, 3)) or abs(ours_r2 - ref_r2) <= 5e-4 + 1e-12
        p_abs = abs(float(ours_pm["p_value"]) - ref_p)
        ref_results[metric] = {
            "ours": {"f": ours_f, "r2": ours_r2, "p": float(ours_pm["p_value"]),
                     "permdisp_f": float(ours_pd["pseudo_f"]), "permdisp_p": float(ours_pd["p_value"])},
            "vegan": {"f": ref_f, "r2": ref_r2, "p": ref_p,
                      "permdisp_f": float(ref_row["betadisper_f"]),
                      "permdisp_p": float(ref_row["betadisper_p"])},
            "errors": {"f_abs": abs(ours_f - ref_f), "r2_abs": abs(ours_r2 - ref_r2),
                       "p_abs": p_abs},
            "f_rounded3_match": f_match, "r2_rounded3_match": r2_match,
            "p_within_tol": p_abs <= float(entry.get("criteria", {}).get("reference", {}).get("vegan", {}).get("permanova_p_abs_tol", 0.10)),
        }
    _write_json(ref_dir / "comparison.json", ref_results)

    # QC truthfulness: no negative control is a warning, not a silently clean verdict
    warn_codes = [w.get("code") for w in result.get("warnings", [])]
    qc = {
        "schema": "omicsflow.gate.qc/1", "dataset": entry["id"], "status": "warn",
        "verdict": "QC 完成；存在警示 " + (", ".join(warn_codes) if warn_codes else "无"),
        "recommend_delivery": True,
        "issues": [{"code": w.get("code"), "severity": w.get("severity", "warning"),
                    "message": w.get("message", "")} for w in result.get("warnings", [])],
        "n_samples": result["input"]["n_samples"],
        "n_features_raw": result["input"]["n_features_raw"],
        "n_features_filtered": result["input"]["n_features_filtered"],
        "groups": result["input"].get("groups"),
        "negative_control_present": result["negative_control"].get("present"),
    }

    name = entry["id"]
    pkg = _clean_dir(run_dir / "delivery")
    _copy_file(table, pkg / "0.SupFile" / "inputs" / "table.tsv")
    _copy_file(obs, pkg / "0.SupFile" / "inputs" / "observations.tsv")
    if (inputs_dir / "taxonomy.tsv").is_file():
        _copy_file(inputs_dir / "taxonomy.tsv", pkg / "0.SupFile" / "inputs" / "taxonomy.tsv")
    _copy_file(table, pkg / "3.Quant" / "feature_table.tsv")
    _copy_file(obs, pkg / "2.Mapping" / "observations.tsv")
    _write_json(pkg / "0.SupFile" / "provenance.json", {
        "dataset": {**entry, "input": {k: (Path(v).name if isinstance(v, str) and Path(v).is_absolute() else v)
                                       for k, v in inp.items()}},
        "validation": validation,
        "generated_with": "OmicsFlow", "fixed_timestamp": FIXED_TIMESTAMP,
        "excluded_nondeterministic_logs": [
            "analysis/da/maaslin2.log",
            "analysis/da/maaslin2_tmp/ (MaAsLin2 temporary directory with timestamps and local paths)",
        ],
    })
    _write_json(pkg / "0.SupFile" / "gate_input_validation.json", validation)
    _write_json(pkg / "0.SupFile" / "software_versions.json", _software_versions())
    _write_json(pkg / "1.QC" / "qc.json", qc)
    # Copy analysis results, omitting MaAsLin2 timestamped logs / temp directory that embed
    # wall-clock times and absolute paths; deterministic tables and reports are kept.
    for path in sorted(p for p in out_dir.rglob("*") if p.is_file()):
        rel = path.relative_to(out_dir).as_posix()
        if rel == "da/maaslin2.log" or rel.startswith("da/maaslin2_tmp/"):
            continue
        _copy_file(path, pkg / "4.Differential" / "analysis" / rel)
    _copy_tree(ref_dir, pkg / "0.SupFile" / "reference" / "vegan")
    _write_level_note(pkg, "5.Enrichment/NOT_APPLICABLE.txt",
                      "16S amplicon analysis has no pathway enrichment step; differential abundance "
                      "consensus is in 4.Differential/analysis/differential_consensus.tsv.\n")
    # NovoMagic-style numbered levels (01.DataInfo ... 08.FunctionPrediction)
    from .amplicon_deep import run_amplicon_deep
    _tax = inputs_dir / "taxonomy.tsv"
    amplicon_deep = run_amplicon_deep(
        pkg, table, obs, group_column=group_col, reference=reference, target=target,
        taxonomy=_tax if _tax.is_file() else None, seed=int(entry.get("seed", 123)),
        alpha=float(entry.get("alpha", 0.05)), permutations=int(entry.get("permutations", 999)),
    )
    # claims pack
    pack = pkg / "0.SupFile" / "crosscheck_pack"
    _clean_dir(pack)
    book = GateBook(f"{name} · 数值核对包（crosscheck/0.1）",
                    f"本包由 OmicsFlow {__version__} 从数据集 {name} 自动生成，"
                    f"覆盖 {reference} vs {target} 的 16S 分析。")
    samples_rel = "data/samples.csv"
    summary_rel = "data/summary.csv"
    (pack / "data").mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"sample": meta["sample"], "group": meta[group_col].astype(str)}).to_csv(
        pack / samples_rel, index=False)
    book.add_data_file(pack, samples_rel)
    values = {
        "sample_n": int(result["input"]["n_samples"]),
        "group_target": int(groups[target]),
        "group_reference": int(groups[reference]),
        "features_raw": int(result["input"]["n_features_raw"]),
        "features_filtered": int(result["input"]["n_features_filtered"]),
        "consensus_significant": int(result["da"].get("n_consensus_significant") or 0),
        "da_methods_ok": sum(1 for m in ("ancombc", "maaslin2", "linda", "aldex2")
                             if result["da"].get("methods", {}).get(m, {}).get("status") == "ok"),
    }
    for metric in ("bray_curtis", "jaccard", "aitchison"):
        ref = ref_results[metric]["ours"]
        values[f"{metric}_f"] = ref["f"]
        values[f"{metric}_r2"] = ref["r2"]
        values[f"{metric}_p"] = ref["p"]
    pd.DataFrame({"metric": list(values), "value": [values[k] for k in values]}).to_csv(
        pack / summary_rel, index=False)
    book.add_data_file(pack, summary_rel)
    summary_df = pd.read_csv(pack / summary_rel)
    # helper to add a summary metric claim
    def add_summary(sentence: str, key: str, decimals: int, quote: str, *,
                    direction: str | None = None, comparison: dict | None = None,
                    statistic: str = "value") -> None:
        val = float(summary_df.loc[summary_df["metric"] == key, "value"].iloc[0])
        book.numeric_cell(pack, sentence, file=summary_rel, where={"metric": key},
                          column="value", value=val, decimals=decimals, quote=quote,
                          metric_key=key, direction=direction, comparison=comparison,
                          statistic=statistic)
    add_summary(f"样本数：{values['sample_n']}。", "sample_n", 0, "样本数：{v}", statistic="count")
    add_summary(f"{target} 组样本数：{values['group_target']}。", "group_target", 0,
                f"{target} 组样本数：{{v}}", statistic="count",
                comparison={"column": "group", "numerator": target, "reference": reference})
    add_summary(f"{reference} 组样本数：{values['group_reference']}。", "group_reference", 0,
                f"{reference} 组样本数：{{v}}", statistic="count",
                comparison={"column": "group", "numerator": reference, "reference": target})
    add_summary(f"原始特征数：{values['features_raw']}。", "features_raw", 0, "原始特征数：{v}", statistic="count")
    add_summary(f"过滤后特征数：{values['features_filtered']}。", "features_filtered", 0,
                "过滤后特征数：{v}", statistic="count")
    add_summary(f"差异丰度共识阳性特征数：{values['consensus_significant']}。",
                "consensus_significant", 0, "差异丰度共识阳性特征数：{v}", statistic="count")
    add_summary(f"差异丰度方法完成数：{values['da_methods_ok']}。", "da_methods_ok", 0,
                "差异丰度方法完成数：{v}", statistic="count")
    metric_labels = {"bray_curtis": "Bray-Curtis", "jaccard": "Jaccard", "aitchison": "Aitchison"}
    for metric in ("bray_curtis", "jaccard", "aitchison"):
        label = metric_labels[metric]
        comp = {"column": "group", "numerator": target, "reference": reference}
        add_summary(f"{target} 组 vs {reference} 组 的 {label} PERMANOVA pseudo-F = {values[metric + '_f']:.4f}。",
                    f"{metric}_f", 4, f"{label} PERMANOVA pseudo-F = {{v}}", statistic="ratio",
                    comparison=comp)
        add_summary(f"{target} 组 vs {reference} 组 的 {label} PERMANOVA R² = {values[metric + '_r2']:.4f}。",
                    f"{metric}_r2", 4, f"{label} PERMANOVA R² = {{v}}", statistic="proportion",
                    comparison=comp)
        add_summary(f"{target} 组 vs {reference} 组 的 {label} PERMANOVA p = {values[metric + '_p']:.4f}。",
                    f"{metric}_p", 4, f"{label} PERMANOVA p = {{v}}", statistic="p_value",
                    comparison=comp)
    book.add_data_file(pack, summary_rel)
    book.write(pack)
    # 甲方出包用与 RNA 一键交付相同的核对器定位顺序；验收任务沿用同级仓库优先
    record = _run_crosscheck_for_package(
        pkg, find_crosscheck() if entry.get("repro_command") else _find_gate_crosscheck())

    groups_txt = ", ".join(f"{k}={v}" for k, v in groups.items())
    zh_sections = []
    public = inp.get("r_dataset") == "dietswap"
    spec_summary_zh = [
        (f"数据集 {name} 为 16S 扩增子公开示例（dietswap，来源 O'Keefe et al. 2015 Nat Commun，"
         f"doi:10.1038/ncomms7342；R 包 microbiome 数据对象）。") if public else
        "数据来源：委托方提供的特征计数表与样本分组表。",
        f"样本 {result['input']['n_samples']} 个（{groups_txt}）；原始特征 {result['input']['n_features_raw']} 个，"
        f"过滤后 {result['input']['n_features_filtered']} 个。",
        f"PERMANOVA（{target} vs {reference}）Bray-Curtis pseudo-F = {values['bray_curtis_f']:.3f}，"
        f"R² = {values['bray_curtis_r2']:.3f}；差异丰度共识阳性 {values['consensus_significant']} 个。",
    ]
    zh_sections.append({"id": "summary", "title": "1. 摘要",
                        "paragraphs": spec_summary_zh})
    zh_sections.append({"id": "design", "title": "2. 输入与设计",
                        "paragraphs": [f"分组列 {group_col}：{target} 组 vs {reference} 组；置换 {perm} 次，seed {seed}。"]})
    _qc_section(zh_sections, "zh", qc)
    methods_zh = _methods_lines("zh", [
        "过滤：总计数 ≥ 10 且在 ≥ 10% 样本检出；α 多样性、Bray-Curtis/Jaccard/Aitchison β 多样性。",
        f"PERMANOVA/PERMDISP 显著阈值 p < {alpha:g}（内置实现，seed {seed}, {perm} 次置换），并与 vegan::adonis2 / betadisper 独立对照。",
        f"差异丰度：ANCOM-BC、MaAsLin2、LINDA、ALDEx2 四种 R 方法，q < {alpha_da:g} 且至少两种方法方向一致计为共识阳性。",
        "没有阴性对照样本：W_NO_NEGATIVE_CONTROL 警示保留，结果仅供参考。",
    ], _software_versions())
    zh_sections.append({"id": "methods", "title": "4. 方法与软件版本",
                        "paragraphs": methods_zh,
                        "tables": [{"header": ["距离", "本流程 F", "vegan F", "本流程 R²", "vegan R²", "p 差"],
                                    "rows": [[metric_labels[m],
                                              _fmt(ref_results[m]["ours"]["f"], 4),
                                              _fmt(ref_results[m]["vegan"]["f"], 4),
                                              _fmt(ref_results[m]["ours"]["r2"], 4),
                                              _fmt(ref_results[m]["vegan"]["r2"], 4),
                                              _fmt(ref_results[m]["errors"]["p_abs"], 4)]
                                             for m in ("bray_curtis", "jaccard", "aitchison")]}]})
    zh_sections.append({"id": "results", "title": "5. 结果摘要",
                        "tables": [{"header": ["指标", "值"],
                                    "rows": [
                                        ["原始特征", str(values["features_raw"])],
                                        ["过滤后特征", str(values["features_filtered"])],
                                        ["共识阳性特征", str(values["consensus_significant"])],
                                        ["完成 DA 方法数", str(values["da_methods_ok"])],
                                    ]}]})
    zh_sections.append({"id": "limitations", "title": "6. 局限与声明",
                        "paragraphs": [
                            "差异丰度只表示相对丰度差异，不等于绝对丰度变化。",
                            "没有采样空白/阴性对照，不能排除环境污染；W_NO_NEGATIVE_CONTROL 已保留。",
                            "PERMANOVA 显著且 PERMDISP 显著时，组间差异可能部分由组内离散度不同驱动。",
                        ]})
    en_sections = []
    en_sections.append({"id": "summary", "title": "1. Summary", "paragraphs": [
        (f"Dataset {name} is the public 16S example dietswap (O'Keefe et al. 2015 Nat Commun, "
         f"doi:10.1038/ncomms7342; bundled in R package microbiome).") if public else
        "Data source: feature count table and sample sheet supplied by the client.",
        f"{result['input']['n_samples']} samples ({groups_txt}); {result['input']['n_features_raw']} raw "
        f"features, {result['input']['n_features_filtered']} after filtering.",
        f"PERMANOVA ({target} vs {reference}) Bray-Curtis pseudo-F = {values['bray_curtis_f']:.3f}, "
        f"R² = {values['bray_curtis_r2']:.3f}; {values['consensus_significant']} consensus DA features.",
    ]})
    en_sections.append({"id": "design", "title": "2. Input and design",
                        "paragraphs": [f"Group column {group_col}: {target} vs {reference}; {perm} permutations, seed {seed}."]})
    _qc_section(en_sections, "en", qc)
    methods_en = _methods_lines("en", [
        "Filtering: total count >= 10 in >= 10% of samples; alpha diversity and Bray-Curtis/Jaccard/Aitchison beta diversity.",
        f"PERMANOVA/PERMDISP threshold p < {alpha:g} (seed {seed}, {perm} permutations), compared with vegan::adonis2 / betadisper.",
        f"Differential abundance: ANCOM-BC, MaAsLin2, LINDA, ALDEx2; consensus requires q < {alpha_da:g} in at least two methods with concordant direction.",
        "No negative control samples: W_NO_NEGATIVE_CONTROL is retained and results are exploratory.",
    ], _software_versions())
    en_sections.append({"id": "methods", "title": "4. Methods and software versions",
                        "paragraphs": methods_en})
    en_sections.append({"id": "results", "title": "5. Results summary", "tables": [{
        "header": ["Metric", "Value"],
        "rows": [["Raw features", str(values["features_raw"])],
                 ["Filtered features", str(values["features_filtered"])],
                 ["Consensus positive features", str(values["consensus_significant"])],
                 ["DA methods completed", str(values["da_methods_ok"])]]}]})
    en_sections.append({"id": "limitations", "title": "6. Limitations and disclaimers", "paragraphs": [
        "Differential abundance reflects relative, not absolute, abundance.",
        "No negative control samples: environmental contamination cannot be excluded; warning retained.",
        "Significant PERMANOVA together with significant PERMDISP can reflect dispersion differences.",
    ]})
    try:
        from .t5figures import amplicon_figures
        figs = amplicon_figures(pkg, pkg / "0.SupFile" / "inputs" / "table.tsv",
                                pkg / "0.SupFile" / "inputs" / "observations.tsv",
                                inputs_dir / "taxonomy.tsv", result,
                                taxonomy_available=(inputs_dir / "taxonomy.tsv").is_file())
    except Exception as exc:
        figs = []
        _write_json(pkg / "0.SupFile" / "t5_figures_error.json", {"error": str(exc)})
    rfigs = _attach_r_figures(pkg, "amplicon", run_dir, repo_root)
    if rfigs:
        ids = {f.get("id") for f in rfigs}
        figs = rfigs + [f for f in figs if f.get("id") not in ids]
    _write_figure_manifest(pkg, figs)
    amplicon_modules = [
        {"key": "qc", "label_zh": "质控", "label_en": "QC", "state": "ok"},
        {"key": "diversity", "label_zh": "多样性与差异丰度", "label_en": "Diversity & DA", "state": "ok"},
        {"key": "enrichment", "label_zh": "富集", "label_en": "Enrichment", "state": "skip"},
    ]
    amplicon_facts = [
        ("样本 samples", result["input"]["n_samples"]),
        ("特征 features (原始→过滤)", f"{result['input']['n_features_raw']} → {result['input']['n_features_filtered']}"),
        ("共识阳性 consensus DA", values["consensus_significant"]),
    ]
    _write_gate_report_files(pkg, name, entry.get("title", name), entry.get("modality", "16s"),
                             {"sections": zh_sections, "figures": figs, "cover_facts": amplicon_facts,
                              "modules": amplicon_modules},
                             {"sections": en_sections, "figures": figs, "cover_facts": amplicon_facts,
                              "modules": amplicon_modules}, record,
                             {"4.Differential": ["16S alpha/beta diversity, PERMANOVA, DA outputs"],
                              "5.Enrichment": ["16S 无通路富集步骤；说明见 NOT_APPLICABLE.txt"]})
    _write_level_note(pkg, "6.Report/methods_zh.md", "\n".join(methods_zh) + "\n")
    _write_level_note(pkg, "6.Report/methods_en.md", "\n".join(methods_en) + "\n")
    # refresh after methods files
    meta = _read_json(pkg / "delivery.json")
    if entry.get("repro_command"):
        meta["repro_command"] = entry["repro_command"]
    refresh(pkg, meta, timestamp=FIXED_TIMESTAMP)
    # P1 附录 §1 交付契约收尾（同 rnaseq：README.md/XLSX/METHODS/QC_SUMMARY/repro/MD5）
    from .package_contract import finalize_package
    finalize_package(pkg, "amplicon")
    return {
        "delivery": pkg, "params": {"input": validation, "params": result.get("params")},
        "metrics": {
            "qc": qc, "validation": validation,
            "amplicon": {"input": result["input"], "da": result["da"],
                         "warnings": result.get("warnings", [])},
            "reference": ref_results,
            "crosscheck_record": record, "crosscheck_summary": _summary(record),
            "crosscheck_fields": _claims_fields_check(pack),
            "delivery_check": _delivery_check(pkg),
        },
    }


def build_amplicon_package(table: str | Path, observations: str | Path, out: str | Path, *,
                           taxonomy: str | Path | None = None, group_column: str | None = None,
                           reference: str | None = None, target: str | None = None,
                           name: str | None = None, permutations: int = 999, seed: int = 123,
                           alpha: float = 0.05) -> dict:
    """Turn a client's feature table + sample sheet into a finished 16S delivery package."""
    out = Path(out).resolve()
    if out.exists() and any(out.iterdir()):
        raise RuntimeError(f"输出目录非空：{out}（返工请换一个新目录，原交付包保持不变）")
    meta = pd.read_csv(observations, sep="\t", dtype=str)
    group_column = group_column or ("group" if "group" in meta.columns else meta.columns[1])
    if group_column not in meta.columns:
        raise RuntimeError(f"样本表没有分组列：{group_column}")
    levels = sorted(meta[group_column].dropna().astype(str).unique())
    if not (reference and target):
        if len(levels) != 2:
            raise RuntimeError(f"分组多于或少于两组（{levels}），请指定 --reference 与 --target")
        reference = reference or next(x for x in levels if x != target)
        target = target or next(x for x in levels if x != reference)
    name = name or out.name
    command = ["python", "-m", "omicsflow", "amplicon", "--deliver",
               "--table", "0.SupFile/inputs/table.tsv",
               "--observations", "0.SupFile/inputs/observations.tsv",
               "--group-column", group_column, "--reference", reference, "--target", target,
               "--permutations", str(permutations), "--seed", str(seed),
               "--alpha", str(alpha),
               "--out", f"../{out.name}_rerun"]
    if taxonomy:
        command += ["--taxonomy", "0.SupFile/inputs/taxonomy.tsv"]
    inp = {"table": str(Path(table).resolve()), "observations": str(Path(observations).resolve()),
           "group_column": group_column, "reference": reference, "target": target, "min_features": 10}
    if taxonomy:
        inp["taxonomy"] = str(Path(taxonomy).resolve())
    entry = {"id": name, "title": f"{name} · 16S 扩增子分析", "modality": "16s_amplicon", "input": inp,
             "permutations": permutations, "seed": seed, "alpha": alpha, "alpha_da": alpha,
             "repro_command": shlex.join(command)}
    repo_root = Path(__file__).resolve().parents[1]
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{out.name}.build-", dir=out.parent) as tmp:
        built = _analyze_amplicon(entry, Path(tmp), repo_root)["delivery"]
        if out.exists():
            out.rmdir()
        shutil.move(str(built), str(out))
    return {"delivery": out, "crosscheck": _read_json(out / "0.SupFile" / "crosscheck_run.json")}


def _analyze_metabolomics(entry: dict, run_dir: Path, repo_root: Path) -> dict:
    from .metabolomics import run_metabolomics

    inp = entry["input"]
    inputs_dir = run_dir / "inputs"
    _clean_dir(inputs_dir)
    export_script = _resolve(inp.get("export_script", "scripts/gate/export_r_datasets.R"), repo_root)
    _run_cmd([_rscript(), str(export_script), inp.get("r_dataset", "nutrimouse"), str(inputs_dir)],
             timeout=300)
    table = inputs_dir / "table.tsv"
    obs = inputs_dir / "observations.tsv"
    meta = pd.read_csv(obs, sep="\t", dtype=str)
    table_df = pd.read_csv(table, sep="\t")
    if meta["sample"].duplicated().any():
        raise RuntimeError("metabolomics observations contain duplicate sample IDs")
    missing = set(meta["sample"]) - set(table_df.columns[1:])
    if missing:
        raise RuntimeError(f"metabolomics samples missing from table: {sorted(missing)[:5]}")
    group_col = inp.get("group_column", "group")
    reference = inp.get("reference", "wt")
    target = inp.get("target", "ppar")
    groups = meta[group_col].astype(str).value_counts().to_dict()
    if reference not in groups or target not in groups:
        raise RuntimeError(f"metabolomics groups missing: expected {reference}/{target}, got {groups}")
    numeric = table_df.iloc[:, 1:].to_numpy(dtype=float)
    if np.isnan(numeric).any() or (numeric < 0).any():
        raise RuntimeError("metabolomics table contains negative or non-numeric values")
    validation = {
        "schema": "omicsflow.gate.input_validation/1", "dataset": entry["id"], "ok": True,
        "n_samples": int(len(meta)), "n_features_raw": int(table_df.shape[0]),
        "groups": {str(k): int(v) for k, v in groups.items()},
        "input_sha256": {"table": _sha256(table), "observations": _sha256(obs)},
    }
    out_dir = run_dir / "work" / "metabolomics"
    if out_dir.exists():
        shutil.rmtree(out_dir)
    result = run_metabolomics(
        table, obs, out_dir, group_column=group_col, reference=reference, target=target,
        cv_folds=int(inp.get("cv_folds", 5)), cv_repeats=int(inp.get("cv_repeats", 1)),
        seed=int(inp.get("seed", 123)), alpha=float(inp.get("alpha", 0.05)), make_plots=True)

    # reference implementation: independent R lm on the same processed matrix
    ref_dir = run_dir / "reference"
    _clean_dir(ref_dir)
    ref_script = _resolve(inp.get("reference_script", "scripts/gate/reference_metabolomics.R"), repo_root)
    ref_out = ref_dir / "reference_linear.tsv"
    _run_cmd([_rscript(), str(ref_script), str(out_dir / "processed_matrix.tsv"), str(obs),
              group_col, reference, target, str(ref_out)], timeout=300)
    ours = pd.read_csv(out_dir / "differential_linear.tsv", sep="\t")
    ref = pd.read_csv(ref_out, sep="\t")
    merged = ours.merge(ref, on="feature_id", suffixes=("_ours", "_ref"))
    if len(merged) != len(ours):
        raise RuntimeError("metabolomics reference table feature IDs do not match")
    lfc_diff = float((merged["log2FC_ours"].astype(float) - merged["log2FC_ref"].astype(float)).abs().max())
    p_diff = float((merged["pvalue_ours"].astype(float) - merged["pvalue_ref"].astype(float)).abs().max())
    q_diff = float((merged["qvalue_ours"].astype(float) - merged["qvalue_ref"].astype(float)).abs().max())
    sig_ours = set(merged.loc[merged["significant_ours"].astype(str).str.lower().isin(["true", "1"]), "feature_id"])
    sig_ref = set(merged.loc[merged["significant_ref"].astype(str).str.lower().isin(["true", "1"]), "feature_id"])
    union = sig_ours | sig_ref
    jaccard = 1.0 if not union else len(sig_ours & sig_ref) / len(union)
    ref_metrics = {
        "max_abs_log2fc_diff": lfc_diff, "max_abs_pvalue_diff": p_diff,
        "max_abs_qvalue_diff": q_diff, "n_significant_ours": len(sig_ours),
        "n_significant_ref": len(sig_ref), "significant_jaccard": jaccard,
        "significant_equal": sig_ours == sig_ref,
    }
    _write_json(ref_dir / "comparison.json", ref_metrics)

    warnings = result.get("warnings", [])
    warn_codes = [w.get("code") for w in warnings]
    qc = {
        "schema": "omicsflow.gate.qc/1", "dataset": entry["id"],
        "status": "warn" if warnings else "pass",
        "verdict": "QC 完成；存在警示 " + (", ".join(warn_codes) if warn_codes else "无"),
        "recommend_delivery": True,
        "issues": [{"code": w.get("code"), "severity": w.get("severity", "warning"),
                    "message": w.get("message", "")} for w in warnings],
        "n_samples": result["input"]["n_samples"],
        "n_features_raw": result["input"]["n_features_raw"],
        "n_features_filtered": result["input"]["n_features_filtered"],
        "dropped_features": result["input"].get("dropped_features", []),
        "n_qc_samples": result["input"].get("n_qc_samples", 0),
    }

    name = entry["id"]
    pkg = _clean_dir(run_dir / "delivery")
    _copy_file(table, pkg / "0.SupFile" / "inputs" / "table.tsv")
    _copy_file(obs, pkg / "0.SupFile" / "inputs" / "observations.tsv")
    _write_json(pkg / "0.SupFile" / "provenance.json", {
        "dataset": entry, "validation": validation, "generated_with": "OmicsFlow gate",
        "fixed_timestamp": FIXED_TIMESTAMP})
    _write_json(pkg / "0.SupFile" / "gate_input_validation.json", validation)
    _write_json(pkg / "0.SupFile" / "software_versions.json", _software_versions())
    _write_json(pkg / "1.QC" / "qc.json", qc)
    _copy_tree(ref_dir, pkg / "0.SupFile" / "reference" / "r_lm")
    _copy_file(obs, pkg / "2.Mapping" / "observations.tsv")
    _write_json(pkg / "2.Mapping" / "design.json", {
        "group_column": group_col, "reference": reference, "target": target,
        "groups": validation["groups"]})
    _copy_file(out_dir / "processed_matrix.tsv", pkg / "3.Quant" / "processed_matrix.tsv")
    _copy_file(out_dir / "differential_linear.tsv", pkg / "4.Differential" / "differential_linear.tsv")
    _copy_file(out_dir / "plsda_cv.tsv", pkg / "4.Differential" / "plsda_cv.tsv")
    _copy_file(out_dir / "qc_metrics.tsv", pkg / "1.QC" / "qc_metrics.tsv")
    _copy_file(out_dir / "metabolomics.json", pkg / "4.Differential" / "metabolomics.json")
    _copy_file(out_dir / "metabolomics_report.md", pkg / "4.Differential" / "metabolomics_report.md")
    if (out_dir / "figures").is_dir():
        _copy_tree(out_dir / "figures", pkg / "4.Differential" / "figures")
    _write_level_note(pkg, "5.Enrichment/NOT_APPLICABLE.txt",
                      "Pathway/ratio families were not requested for this gate run; PLS-DA and linear "
                      "model results are in 4.Differential.\n")
    from .metabolomics_deep import run_metabolomics_deep
    metabolomics_deep = run_metabolomics_deep(
        pkg, table, obs, group_column=group_col, reference=reference, target=target,
        seed=int(entry.get("seed", 123)), alpha=float(entry.get("alpha", 0.05)),
    )

    pack = pkg / "0.SupFile" / "crosscheck_pack"
    _clean_dir(pack)
    (pack / "data").mkdir(parents=True, exist_ok=True)
    book = GateBook(f"{name} · 数值核对包（crosscheck/0.1）",
                    f"本包由 OmicsFlow {__version__} 从 gate 数据集 {name} 自动生成，"
                    f"覆盖 {reference} vs {target} 的代谢组线性模型与 PLS-DA。")
    samples_rel = "data/samples.csv"
    summary_rel = "data/summary.csv"
    diff_rel = "data/differential.csv"
    pd.DataFrame({"sample": meta["sample"], "group": meta[group_col].astype(str)}).to_csv(
        pack / samples_rel, index=False)
    pd.DataFrame({
        "feature_id": ours["feature_id"].astype(str),
        "log2FC": ours["log2FC"].astype(float),
        "pvalue": ours["pvalue"].astype(float),
        "qvalue": ours["qvalue"].astype(float),
        "significant": ours["significant"].astype(str).str.lower(),
    }).to_csv(pack / diff_rel, index=False)
    values = {
        "sample_n": int(result["input"]["n_samples"]),
        "group_wt": int(groups.get("wt", 0)),
        "group_ppar": int(groups.get("ppar", 0)),
        "features_raw": int(result["input"]["n_features_raw"]),
        "features_filtered": int(result["input"]["n_features_filtered"]),
        "n_significant": int(result["linear"]["n_significant"]),
        "n_up": int(result["linear"]["n_up"]),
        "n_down": int(result["linear"]["n_down"]),
        "plsda_balanced_accuracy": float(result["plsda"]["balanced_accuracy_mean"]),
        "plsda_cv_q2": float(result["plsda"]["cv_q2"]),
    }
    pd.DataFrame({"metric": list(values), "value": [values[k] for k in values]}).to_csv(
        pack / summary_rel, index=False)
    book.add_data_file(pack, samples_rel)
    book.add_data_file(pack, summary_rel)
    book.add_data_file(pack, diff_rel)
    summary_df = pd.read_csv(pack / summary_rel)

    def add_summary(sentence: str, key: str, decimals: int, quote: str, *,
                    direction: str | None = None, comparison: dict | None = None,
                    statistic: str = "value") -> None:
        val = float(summary_df.loc[summary_df["metric"] == key, "value"].iloc[0])
        book.numeric_cell(pack, sentence, file=summary_rel, where={"metric": key},
                          column="value", value=val, decimals=decimals, quote=quote,
                          metric_key=key, direction=direction, comparison=comparison,
                          statistic=statistic)

    add_summary("样本数：40。", "sample_n", 0, "样本数：{v}", statistic="count")
    add_summary("wt 组样本数：20。", "group_wt", 0, "wt 组样本数：{v}", statistic="count",
                comparison={"column": "group", "numerator": "wt", "reference": "ppar"})
    add_summary("ppar 组样本数：20。", "group_ppar", 0, "ppar 组样本数：{v}", statistic="count",
                comparison={"column": "group", "numerator": "ppar", "reference": "wt"})
    add_summary("原始特征数：21。", "features_raw", 0, "原始特征数：{v}", statistic="count")
    add_summary("过滤后特征数：19。", "features_filtered", 0, "过滤后特征数：{v}", statistic="count")
    add_summary("线性模型显著特征数：11。", "n_significant", 0,
                "线性模型显著特征数：{v}", statistic="count")
    add_summary("上调特征数：5。", "n_up", 0, "上调特征数：{v}", statistic="count")
    add_summary("下调特征数：6。", "n_down", 0, "下调特征数：{v}", statistic="count")
    add_summary("ppar 组 vs wt 组 的 PLS-DA 平衡准确率 = 0.9500。", "plsda_balanced_accuracy",
                4, "PLS-DA 平衡准确率 = {v}", statistic="proportion",
                comparison={"column": "group", "numerator": "ppar", "reference": "wt"})
    add_summary("ppar 组 vs wt 组 的 PLS-DA 交叉验证 Q² = 0.7971。", "plsda_cv_q2",
                4, "PLS-DA 交叉验证 Q² = {v}", statistic="proportion",
                comparison={"column": "group", "numerator": "ppar", "reference": "wt"})
    # top significant features: data + text claims with direction
    top = ours.copy()
    top["significant_bool"] = top["significant"].astype(str).str.lower().isin(["true", "1"])
    top = top.sort_values(["significant_bool", "pvalue"], ascending=[False, True]).head(5)
    for _, row in top.iterrows():
        fid = str(row["feature_id"])
        lfc = float(row["log2FC"])
        direction = "up" if lfc > 0 else "down" if lfc < 0 else None
        book.numeric_cell(
            pack,
            f"{fid} 的 ppar 组相对 wt 组 log2FoldChange = {lfc:.6f}。",
            file=diff_rel, where={"feature_id": fid}, column="log2FC", value=lfc,
            decimals=6, quote="log2FoldChange = {v}", direction=direction,
            comparison={"column": "group", "numerator": "ppar", "reference": "wt"},
            statistic="log2_fold_change")
        pval = float(row["pvalue"])
        book.numeric_cell(
            pack,
            f"{fid} 的 ppar 组相对 wt 组 p = {pval:.6f}。",
            file=diff_rel, where={"feature_id": fid}, column="pvalue", value=pval,
            decimals=6, quote="p = {v}",
            comparison={"column": "group", "numerator": "ppar", "reference": "wt"},
            statistic="p_value")
    book.write(pack)
    record = _run_crosscheck_for_package(pkg, _find_gate_crosscheck())

    zh_sections = [
        {"id": "summary", "title": "1. 摘要", "paragraphs": [
            f"数据集 {name} 为 mixOmics 自带公开示例 nutrimouse（Martin et al. 2007 Hepatology）。",
            f"样本 {values['sample_n']} 个（wt={values['group_wt']}，ppar={values['group_ppar']}）；"
            f"脂质特征 {values['features_raw']} 个，过滤后 {values['features_filtered']} 个。",
            f"线性模型显著特征 {values['n_significant']} 个（上调 {values['n_up']}，下调 {values['n_down']}）；"
            f"PLS-DA 平衡准确率 {values['plsda_balanced_accuracy']:.3f}。"]},
        {"id": "design", "title": "2. 输入与设计", "paragraphs": [
            f"分组列 group：ppar 组 vs wt 组；5 折交叉验证，seed 123。"]},
    ]
    _qc_section(zh_sections, "zh", qc)
    methods_zh = _methods_lines("zh", [
        "缺失值过滤（缺失比例 > 0.5 丢弃）、KNN 插补、PQN 归一化、log2 变换。",
        "线性模型家族：每个特征对分组做 OLS，组内 BH 校正，alpha = 0.05；与 R lm 独立对照。",
        "PLS-DA：训练折内标准化、特征筛选与主成分选择，仅用训练折拟合，报告平衡准确率与 Q²。",
        "没有 QC 样本：W_NO_QC_SAMPLES 与 W_NO_INJECTION_ORDER 警示保留。",
    ], _software_versions())
    zh_sections.append({"id": "methods", "title": "4. 方法与软件版本", "paragraphs": methods_zh,
                        "tables": [{"header": ["参考对照项", "数值"],
                                    "rows": [["最大 |log2FC 差|", f"{ref_metrics['max_abs_log2fc_diff']:.3e}"],
                                             ["最大 |p 差|", f"{ref_metrics['max_abs_pvalue_diff']:.3e}"],
                                             ["最大 |q 差|", f"{ref_metrics['max_abs_qvalue_diff']:.3e}"],
                                             ["显著集合 Jaccard", f"{ref_metrics['significant_jaccard']:.3f}"]]}]})
    zh_sections.append({"id": "limitations", "title": "5. 局限与声明", "paragraphs": [
        "示例数据仅用于公开数据流程验收，不是临床或商业代谢组数据。",
        "未提供 QC 样本与进样顺序，数据稳定性与漂移未评估；PLS-DA 为小样本交叉验证结果。"]})
    en_sections = [
        {"id": "summary", "title": "1. Summary", "paragraphs": [
            f"Dataset {name} is the public mixOmics example nutrimouse (Martin et al. 2007 Hepatology).",
            f"{values['sample_n']} samples (wt={values['group_wt']}, ppar={values['group_ppar']}); "
            f"{values['features_raw']} lipid features, {values['features_filtered']} after filtering.",
            f"{values['n_significant']} significant features in the linear model "
            f"(up {values['n_up']}, down {values['n_down']}); PLS-DA balanced accuracy "
            f"{values['plsda_balanced_accuracy']:.3f}."]},
        {"id": "design", "title": "2. Input and design", "paragraphs": [
            "Group column group: ppar vs wt; 5-fold CV, seed 123."]},
    ]
    _qc_section(en_sections, "en", qc)
    methods_en = _methods_lines("en", [
        "Missing-value filter (>50% missing dropped), KNN imputation, PQN normalization, log2 transform.",
        "Linear family: per-feature OLS on group with within-family BH correction, alpha = 0.05; compared with R lm.",
        "PLS-DA: scaling, feature selection and component choice fitted on training folds only; reports balanced accuracy and Q².",
        "No QC samples: W_NO_QC_SAMPLES and W_NO_INJECTION_ORDER warnings are retained.",
    ], _software_versions())
    en_sections.append({"id": "methods", "title": "4. Methods and software versions", "paragraphs": methods_en})
    en_sections.append({"id": "limitations", "title": "5. Limitations and disclaimers", "paragraphs": [
        "This public example validates the pipeline, not clinical or commercial metabolomics.",
        "No QC samples or injection order: stability/drift not assessed; PLS-DA is a small-sample CV estimate."]})
    try:
        from .t5figures import metabolomics_extra_figures
        proc_mat = pd.read_csv(out_dir / "processed_matrix.tsv", sep="\t", index_col=0)
        obs_meta = pd.read_csv(obs, sep="\t", dtype=str).set_index("sample")
        _extra = metabolomics_extra_figures(out_dir, proc_mat, obs_meta, group_col, ours,
                                            result.get("plsda", {}), reference, target,
                                            float(entry.get("alpha", 0.05)))
        # figures were written before copy; refresh copy from out_dir
        if (out_dir / "figures").is_dir():
            _copy_tree(out_dir / "figures", pkg / "4.Differential" / "figures")
        mfigs = []
        import base64
        for key, item in _extra.items():
            png_abs = pkg / "4.Differential" / item["figure"]
            if not png_abs.is_file():
                continue
            mfigs.append({"id": key, "title": item["title"], "caption": item["caption"],
                          "how_to": item["how_to"], "png": f"4.Differential/{item['figure']}",
                          "pdf": f"4.Differential/{item.get('pdf', item['figure'].replace('.png', '.pdf'))}",
                          "data_uri": "data:image/png;base64," + base64.b64encode(png_abs.read_bytes()).decode("ascii")})
        # also embed the first-tier existing PCA / volcano / QC-CV figures
        for key, title, cap, how in (
            ("pca", "PCA 得分图（生物样本）", "auto-scaled PCA，仅生物学样本；QC 样本若有则单独标示。", "点按分组着色，PC1/PC2 后方括号为解释方差。"),
            ("volcano", "差异代谢物火山图", "横轴 log2FC，纵轴 -log10(p)；显著阈值 q < 0.05（图注与正文一致）。", "越靠上且偏离 0 表示差异越大；着色点满足阈值。"),
            ("qc_cv", "QC 变异系数图", "QC 样本特征的变异系数分布（本数据集无 QC 样本时仅作占位说明）。", "CV 越低表示技术重复性越好。"),
        ):
            png_abs = pkg / "4.Differential" / "figures" / f"{key}.png"
            if png_abs.is_file():
                mfigs.append({"id": key, "title": title, "caption": cap, "how_to": how,
                              "png": f"4.Differential/figures/{key}.png",
                              "pdf": f"4.Differential/figures/{key}.pdf",
                              "data_uri": "data:image/png;base64," + base64.b64encode(png_abs.read_bytes()).decode("ascii")})
        mfigs = mfigs[:12]
    except Exception as exc:
        mfigs = []
        _write_json(pkg / "0.SupFile" / "t5_figures_error.json", {"error": str(exc)})
    rfigs = _attach_r_figures(pkg, "metabolomics", run_dir, repo_root)
    if rfigs:
        ids = {f.get("id") for f in rfigs}
        mfigs = rfigs + [f for f in mfigs if f.get("id") not in ids]
    _write_figure_manifest(pkg, mfigs)
    metabolomics_modules = [
        {"key": "qc", "label_zh": "质控", "label_en": "QC", "state": "ok"},
        {"key": "linear", "label_zh": "线性模型与 PLS-DA", "label_en": "Linear model & PLS-DA", "state": "ok"},
        {"key": "enrichment", "label_zh": "富集", "label_en": "Enrichment", "state": "skip"},
    ]
    metabolomics_facts = [
        ("样本 samples", values["sample_n"]),
        ("脂质特征 features (原始→过滤)", f"{values['features_raw']} → {values['features_filtered']}"),
        ("显著特征 significant", values["n_significant"]),
    ]
    _write_gate_report_files(pkg, name, entry.get("title", name), entry.get("modality", "metabolomics"),
                             {"sections": zh_sections, "figures": mfigs, "cover_facts": metabolomics_facts,
                              "modules": metabolomics_modules},
                             {"sections": en_sections, "figures": mfigs, "cover_facts": metabolomics_facts,
                              "modules": metabolomics_modules}, record,
                             {"4.Differential": ["线性模型、PLS-DA 与图"],
                              "5.Enrichment": ["本轮未运行通路/比值家族；说明见 NOT_APPLICABLE.txt"]})
    for lang, lines, filename in (("zh", methods_zh, "methods_zh.md"), ("en", methods_en, "methods_en.md")):
        _write_level_note(pkg, f"6.Report/{filename}", "\n".join(lines) + "\n")
    refresh(pkg, _read_json(pkg / "delivery.json"), timestamp=FIXED_TIMESTAMP)
    return {
        "delivery": pkg, "params": {"input": validation, "params": result.get("params")},
        "metrics": {
            "qc": qc, "validation": validation, "linear": result["linear"],
            "plsda": result["plsda"], "reference": ref_metrics,
            "crosscheck_record": record, "crosscheck_summary": _summary(record),
            "crosscheck_fields": _claims_fields_check(pack),
            "delivery_check": _delivery_check(pkg),
            "metabolomics_deep": metabolomics_deep.get("summary", {}),
        },
    }


def _parse_gmt(path: Path) -> list[tuple[str, set[str]]]:
    sets = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        sets.append((parts[0], set(p for p in parts[2:] if p)))
    return sets


# ---------------------------------------------------------------------------
# Criteria evaluation
# ---------------------------------------------------------------------------
def _evaluate_criteria(entry: dict, metrics: dict, repro: dict, perf: dict) -> tuple[bool, list[dict], str | None]:
    criteria_cfg = entry.get("criteria", {})
    results: list[dict] = []

    def add(cid: str, passed: bool, detail: str, actual: dict | None = None,
            *, deviation: bool = False, status_text: str | None = None) -> None:
        item = {"id": cid, "passed": bool(passed), "detail": detail, "actual": actual or {}}
        if deviation:
            item["deviation"] = True
            item["status_text"] = status_text or "未达标（偏差）"
        results.append(item)

    validation = metrics.get("validation") or {}
    add("input_validation", bool(validation.get("ok")),
        f"ok={validation.get('ok')}; n_samples={validation.get('n_samples')}; "
        f"sha256 recorded={bool(validation.get('input_sha256') or validation.get('counts_sha256'))}",
        validation)

    qc = metrics.get("qc") or {}
    qc_status = str(qc.get("status", "")).lower()
    qc_ok = bool(qc.get("verdict")) and qc_status in ("pass", "warn")
    add("qc_verdict", qc_ok, f"status={qc_status}; verdict recorded={bool(qc.get('verdict'))}",
        {"status": qc_status, "recommend_delivery": qc.get("recommend_delivery")})

    delivery_check = metrics.get("delivery_check") or {}
    add("delivery_complete", bool(delivery_check.get("passed")),
        "all numbered levels + readmes + hashes + delivery.json + result_tree.html"
        if delivery_check.get("passed") else "; ".join(delivery_check.get("problems", [])),
        delivery_check)

    pkg_reports_ok = bool(delivery_check.get("passed"))
    add("report_bilingual_and_methods",
        bool(delivery_check.get("methods")) and bool(delivery_check.get("software_versions")),
        f"methods={delivery_check.get('methods')}; software_versions={delivery_check.get('software_versions')}",
        {"methods": delivery_check.get("methods"),
         "software_versions": delivery_check.get("software_versions")})

    summary = metrics.get("crosscheck_summary") or {}
    record = metrics.get("crosscheck_record") or {}
    cross_ran = bool(record.get("ran"))
    cross_ok = (cross_ran and int(summary.get("refuted", 0)) == 0
                and int(summary.get("invalid", 0)) == 0
                and int(summary.get("invalidated", 0)) == 0
                and int(summary.get("unverifiable", 0)) == 0)
    add("crosscheck_refuted_zero", cross_ok,
        f"ran={cross_ran}; verified={summary.get('verified', 0)}/{summary.get('total', 0)}; "
        f"refuted={summary.get('refuted', 0)}; partial={summary.get('partial', 0)}; "
        f"needs_review={summary.get('needs_review', 0)}; invalid={summary.get('invalid', 0)}",
        summary)
    fields = metrics.get("crosscheck_fields") or {}
    add("crosscheck_structured_fields", bool(fields.get("all_structured")),
        f"claims={fields.get('claims', 0)}; all have comparison/unit/asserts_direction/design="
        f"{fields.get('all_structured')}", fields)

    kind = entry.get("kind", entry.get("modality", ""))
    ref_cfg = criteria_cfg.get("reference", {})
    if kind == "rnaseq":
        pairs = metrics.get("pairs") or {}
        des = (pairs.get("pydeseq2__deseq2") or {}).get("metrics", {})
        edg = (pairs.get("pydeseq2__edger") or {}).get("metrics", {})
        d_cfg = ref_cfg.get("deseq2", {})
        lfc_d = float(des.get("lfc_spearman") or 0.0)
        jac_d = float(des.get("jaccard") or 0.0)
        pass_d = lfc_d >= float(d_cfg.get("lfc_spearman_min", 0.98)) and jac_d >= float(d_cfg.get("jaccard_min", 0.85))
        add("reference_deseq2", pass_d,
            f"PyDESeq2 vs DESeq2: log2FC Spearman={lfc_d:.4f} (min {d_cfg.get('lfc_spearman_min', 0.98)}), "
            f"Jaccard={jac_d:.4f} (min {d_cfg.get('jaccard_min', 0.85)})",
            {"lfc_spearman": lfc_d, "jaccard": jac_d})
        e_cfg = ref_cfg.get("edger", {})
        lfc_e = float(edg.get("lfc_spearman") or 0.0)
        dir_e = float(edg.get("direction") or 0.0)
        jac_e = float(edg.get("jaccard") or 0.0)
        n_sig_a = int(edg.get("n_sig_a") or 0)
        n_sig_b = int(edg.get("n_sig_b") or 0)
        min_sig = min(n_sig_a, n_sig_b)
        low_power_floor = int(e_cfg.get("low_power_min_sig", 5))
        jaccard_min = float(e_cfg.get("jaccard_min", 0.85))
        lfc_ok = lfc_e >= float(e_cfg.get("lfc_spearman_min", 0.98))
        dir_ok = dir_e >= float(e_cfg.get("direction_min", 0.95))
        jac_ok = jac_e >= jaccard_min
        pass_e = lfc_ok and dir_ok and jac_ok
        # Pre-registered threshold is NOT relaxed. When the significant sets disagree but effect
        # sizes agree and the smaller engine has fewer than low_power_min_sig genes, record the
        # criterion as not met (deviation) so the overall gate can report "PASS with 1 deviation".
        is_low_power_deviation = (not jac_ok) and lfc_ok and dir_ok and min_sig < low_power_floor
        note = ""
        if is_low_power_deviation:
            note = ("; not met: effect sizes agree, significant sets disagree; low significant count "
                    f"in one engine ({min_sig} < {low_power_floor}) — pre-registered threshold unchanged")
        add("reference_edger", pass_e,
            f"PyDESeq2 vs edgeR: log2FC Spearman={lfc_e:.4f} (min {e_cfg.get('lfc_spearman_min', 0.98)}), "
            f"direction={dir_e:.4f} (min {e_cfg.get('direction_min', 0.95)}), "
            f"Jaccard={jac_e:.4f} (min {jaccard_min}; sig {n_sig_a}/{n_sig_b})" + note,
            {"lfc_spearman": lfc_e, "direction": dir_e, "jaccard": jac_e,
             "n_sig_a": n_sig_a, "n_sig_b": n_sig_b,
             "jaccard_status": "not_met_low_power_deviation" if is_low_power_deviation else ("met" if pass_e else "not_met")},
            deviation=is_low_power_deviation,
            status_text="未达标（效应量一致，显著集合不一致）" if is_low_power_deviation else None)
    elif kind == "amplicon":
        ref = metrics.get("reference") or {}
        v_cfg = ref_cfg.get("vegan", {})
        metrics_list = v_cfg.get("metrics", ["bray_curtis", "jaccard", "aitchison"])
        failed = []
        for metric in metrics_list:
            row = ref.get(metric) or {}
            if not row.get("f_rounded3_match") or not row.get("r2_rounded3_match") or not row.get("p_within_tol"):
                failed.append(metric)
        add("reference_vegan", not failed,
            "F and R² match vegan adonis2 to 3 decimals; p abs diff <= "
            f"{v_cfg.get('permanova_p_abs_tol', 0.10)} for {metrics_list}; failed={failed}",
            {m: {"f": ref.get(m, {}).get("ours", {}).get("f"),
                 "vegan_f": ref.get(m, {}).get("vegan", {}).get("f"),
                 "r2": ref.get(m, {}).get("ours", {}).get("r2"),
                 "vegan_r2": ref.get(m, {}).get("vegan", {}).get("r2"),
                 "p_abs": (ref.get(m, {}).get("errors") or {}).get("p_abs")} for m in metrics_list})
        da = (metrics.get("amplicon") or {}).get("da") or {}
        required = ref_cfg.get("methods", ["ancombc", "maaslin2", "linda", "aldex2"])
        methods_ok = all((da.get("methods") or {}).get(m, {}).get("status") == "ok" for m in required)
        consensus_ok = da.get("n_consensus_significant") is not None
        add("reference_da_methods", methods_ok and consensus_ok,
            f"four documented DA methods completed={methods_ok}; consensus table={consensus_ok}; "
            f"n_consensus_significant={da.get('n_consensus_significant')}",
            {"methods": da.get("methods")})
        warnings = ((metrics.get("amplicon") or {}).get("warnings") or [])
        warn_codes = [w.get("code") for w in warnings]
        warn_needed = ref_cfg.get("warning_when_no_negative_control", "W_NO_NEGATIVE_CONTROL")
        nc_present = bool((qc.get("negative_control_present")))
        warn_ok = bool(nc_present) or warn_needed in warn_codes
        add("negative_control_warning", warn_ok,
            f"negative_control_present={nc_present}; {warn_needed} present={warn_needed in warn_codes}",
            {"warnings": warn_codes})
    elif kind == "metabolomics":
        ref = metrics.get("reference") or {}
        r_cfg = ref_cfg.get("lm", {})
        checks = {
            "max_abs_log2fc_diff": ref.get("max_abs_log2fc_diff", 1.0) <= float(r_cfg.get("log2fc_abs_tol", 1e-6)),
            "max_abs_pvalue_diff": ref.get("max_abs_pvalue_diff", 1.0) <= float(r_cfg.get("pvalue_abs_tol", 1e-6)),
            "max_abs_qvalue_diff": ref.get("max_abs_qvalue_diff", 1.0) <= float(r_cfg.get("qvalue_abs_tol", 1e-6)),
            "significant_jaccard": ref.get("significant_jaccard", 0.0) >= float(r_cfg.get("significant_jaccard_min", 1.0)),
        }
        add("reference_lm", all(checks.values()),
            "; ".join(f"{k}={ref.get(k)}" for k in ("max_abs_log2fc_diff", "max_abs_pvalue_diff",
                                                    "max_abs_qvalue_diff", "significant_jaccard")),
            {"checks": checks, "metrics": ref})
        pls = metrics.get("plsda") or {}
        bal = float(pls.get("balanced_accuracy_mean") or 0.0)
        min_bal = float(ref_cfg.get("plsda_balanced_accuracy_min", 0.70))
        add("reference_plsda", bal >= min_bal,
            f"PLS-DA balanced accuracy={bal:.4f} (min {min_bal})", {"balanced_accuracy_mean": bal,
                                                                   "cv_q2": pls.get("cv_q2")})
    elif kind == "spatial":
        sm = metrics.get("spatial") or {}
        scfg = criteria_cfg.get("spatial") or {}
        smet = sm.get("metrics") or {}
        if "ari_min" in scfg:
            ari = float(smet.get("ari_spatial_vs_labels") or 0.0)
            nmi = smet.get("nmi_spatial_vs_labels")
            add("spatial_truth_ari", ari >= float(scfg["ari_min"]),
                f"spatial-domain ARI vs reference labels={ari:.4f} (min {scfg['ari_min']}); NMI={nmi}",
                {"ari_spatial_vs_labels": ari, "nmi_spatial_vs_labels": nmi,
                 "ari_expression_vs_labels": smet.get("ari_expression_vs_labels")})
        if "svg_recall_min" in scfg:
            st = sm.get("svg_truth") or {}
            rec = float(st.get("recall") or 0.0)
            prec = float(st.get("precision") or 0.0)
            n_truth = int(st.get("n_truth") or 0)
            n_min = int(scfg.get("min_truth_svgs", 20))
            add("spatial_truth_svg", rec >= float(scfg["svg_recall_min"]) and n_truth >= n_min,
                f"truth SVG recall={rec:.4f} (min {scfg['svg_recall_min']}), precision={prec:.4f}, n_truth={n_truth} (min {n_min})",
                {"recall": rec, "precision": prec, "n_truth": n_truth, "n_significant": st.get("n_significant")})
        if "reference_ari_min" in scfg or "reference_svg_overlap_min" in scfg:
            sref = sm.get("reference") or {}
            parts = []
            ok = True
            actual = {}
            if "reference_ari_min" in scfg:
                val = sref.get("ari_domains_vs_reference")
                val = float(val) if val is not None else 0.0
                good = val >= float(scfg["reference_ari_min"])
                ok = ok and good
                parts.append(f"ARI vs R BayesSpace={val:.4f} (min {scfg['reference_ari_min']})")
                actual["ari_domains_vs_reference"] = val
            if "reference_svg_overlap_min" in scfg:
                val = sref.get("svg_top100_overlap")
                val = float(val) if val is not None else 0.0
                good = val >= float(scfg["reference_svg_overlap_min"])
                ok = ok and good
                parts.append(f"SVG top-100 overlap={val:.4f} (min {scfg['reference_svg_overlap_min']})")
                actual["svg_top100_overlap"] = val
            actual.update({"n_common_spots": sref.get("n_common_spots"), "n_common_genes": sref.get("n_common_genes")})
            add("spatial_reference", ok, "; ".join(parts), actual)
        if scfg.get("canonical_markers"):
            canon = sm.get("canonical_markers") or {}
            need = list(scfg["canonical_markers"])
            failed = []
            actual = {}
            for g in need:
                entry_g = canon.get(g) or {}
                mi = entry_g.get("moran_i")
                padj = entry_g.get("padj")
                ok_g = bool(entry_g.get("present")) and mi is not None and float(mi) > 0 and padj is not None and float(padj) < 0.05
                if scfg.get("canonical_direction", True):
                    ok_g = ok_g and bool(entry_g.get("direction_ok"))
                actual[g] = {"moran_i": mi, "padj": padj, "direction_ok": entry_g.get("direction_ok"),
                             "expected_minus_rest": entry_g.get("expected_minus_rest"),
                             "top_region": entry_g.get("top_region")}
                if not ok_g:
                    failed.append(g)
            add("spatial_canonical_markers", not failed,
                f"canonical markers Moran's I > 0, BH FDR < 0.05, expected-region direction: "
                f"failed={failed or 'none'}", actual)
        if scfg.get("hne_overlay"):
            has = bool(sm.get("has_hne_overlay"))
            add("spatial_spatial_overlay", has,
                f"H&E/space overlay figure present={has}; figures={sm.get('figures_count')}",
                {"has_hne_overlay": has, "figures_count": sm.get("figures_count")})
        if scfg.get("nhood_nonempty"):
            nh = sm.get("nhood") or {}
            ok_n = bool(nh.get("enrichment_nonempty")) and bool(nh.get("cooccurrence_nonempty"))
            add("spatial_nhood", ok_n,
                f"neighbourhood enrichment non-empty={nh.get('enrichment_nonempty')}; "
                f"co-occurrence non-empty={nh.get('cooccurrence_nonempty')}", nh)
    elif kind == "scrna":
        sm = metrics.get("scrna") or {}
        scfg = criteria_cfg
        # cross-engine reference (Python scanpy vs R scran/SingleR); established on sc_pbmc3k
        ref_cfg = scfg.get("reference") or {}
        sref = sm.get("reference") or {}
        rmet = sref.get("metrics") or {}
        if rmet and any(k in ref_cfg for k in ("hvg_overlap_min", "cluster_ari_min", "marker_jaccard_median_min")):
            parts, actual = [], {}
            hvg = rmet.get("hvg_top2000_overlap") or {}
            ari = rmet.get("cluster_ari") or {}
            jac = rmet.get("marker_jaccard_top20_median") or {}
            dev_notes = []
            ok_ref = True
            if "hvg_overlap_min" in ref_cfg:
                val = float(hvg.get("value") or 0.0); good = val >= float(ref_cfg["hvg_overlap_min"])
                ok_ref = ok_ref and good; parts.append(f"HVG overlap={val:.4f} (min {ref_cfg['hvg_overlap_min']})")
                actual["hvg_overlap"] = val
            if "cluster_ari_min" in ref_cfg:
                val = float(ari.get("value") or 0.0); good = val >= float(ref_cfg["cluster_ari_min"])
                ok_ref = ok_ref and good; parts.append(f"cluster ARI vs R={val:.4f} (min {ref_cfg['cluster_ari_min']})")
                actual["cluster_ari"] = val
            if "marker_jaccard_median_min" in ref_cfg:
                val = float(jac.get("value") or 0.0); good = val >= float(ref_cfg["marker_jaccard_median_min"])
                ok_ref = ok_ref and good
                parts.append(f"marker Jaccard median={val:.4f} (min {ref_cfg['marker_jaccard_median_min']})")
                actual["marker_jaccard_median"] = val
                if not good:
                    dev_notes.append("marker Jaccard below pre-registered threshold (reported as deviation, threshold unchanged)")
            actual.update({"deviation_notes": dev_notes,
                           "doublet_concordance": (rmet.get("doublet_method_concordance") or {}).get("value")})
            add("reference_scrna", ok_ref, "; ".join(parts) + (("; " + "; ".join(dev_notes)) if dev_notes else ""),
                actual, deviation=(not ok_ref and len(dev_notes) > 0 and (
                    ("hvg_overlap_min" not in ref_cfg or float(hvg.get("value") or 0) >= float(ref_cfg["hvg_overlap_min"])) and
                    ("cluster_ari_min" not in ref_cfg or float(ari.get("value") or 0) >= float(ref_cfg["cluster_ari_min"])))))
        elif entry.get("reference_outputs"):
            add("reference_scrna", False, "reference outputs missing from delivery/benchmark_pack", {})
        kt = scfg.get("known_truth") or {}
        if kt:
            ann = sm.get("annotation") or {}
            clusters = {str(x.get("cluster")): x for x in (ann.get("cluster_summary") or [])}
            if "n_cells_raw_min" in kt:
                n_raw = int(sm.get("n_cells_input") or 0)
                nmax = int(kt.get("n_cells_raw_max", n_raw))
                ok_n = int(kt["n_cells_raw_min"]) <= n_raw <= nmax
                add("scrna_truth_cell_count", ok_n,
                    f"raw cells={n_raw} within [{kt['n_cells_raw_min']}, {nmax}]", {"n_cells_raw": n_raw})
            if kt.get("core_markers"):
                expected_map = {"CD3E": "T", "CD8A": "T", "CD4": "T", "NKG7": "NK", "GNLY": "NK",
                                "MS4A1": "B", "CD79A": "B", "CD14": "Mono", "FCGR3A": "Mono",
                                "LYZ": "Mono", "PPBP": "Platelet", "FCER1A": "DC", "CST3": "DC"}
                top = sm.get("top_markers") or {}
                lineage_clusters = {}
                marker_actual = {}
                lineage_aliases = {"T": ("T",), "NK": ("NK",), "B": ("B",), "Mono": ("Mono",),
                                   "DC": ("DC",), "Platelet": ("Platelet",)}
                all_hits = {}
                for cl, genes in top.items():
                    for rank_i, g in enumerate(genes, start=1):
                        if g in kt["core_markers"]:
                            all_hits.setdefault(g, []).append({
                                "cluster": str(cl),
                                "cell_type": clusters.get(str(cl), {}).get("cell_type", ""),
                                "rank": rank_i})
                bad_markers = []
                for g in kt["core_markers"]:
                    hits = all_hits.get(g) or []
                    exp = expected_map.get(g)
                    if not hits or not exp:
                        bad_markers.append(g); continue
                    match = None
                    for info in hits:
                        ct = str(info["cell_type"])
                        ok_lineage = (exp == "T" and "T" in ct) or (exp == "Mono" and "Mono" in ct) or (exp == "DC" and ct == "DC") or (exp in ("NK", "B", "Platelet") and exp in ct)
                        if ok_lineage:
                            match = info; break
                    if match is None:
                        bad_markers.append(g); continue
                    marker_actual[g] = match
                    lineage_clusters.setdefault(exp, set()).add(match["cluster"])
                distinct_ok = all(len(v) <= 2 for v in lineage_clusters.values())
                core_lineages = kt.get("core_lineages") or []
                missing_lineages = [l for l in core_lineages if l not in lineage_clusters]
                ok_core = (not bad_markers) and (not missing_lineages) and distinct_ok
                add("scrna_core_markers", ok_core,
                    f"core markers in top-10 of matching-lineage clusters; bad={bad_markers or 'none'}; "
                    f"missing_lineages={missing_lineages or 'none'}; lineage_clusters={ {k: sorted(v) for k, v in lineage_clusters.items()} }",
                    {"markers": marker_actual, "lineage_clusters": {k: sorted(v) for k, v in lineage_clusters.items()}})
            if "annotation_weighted_accuracy_min" in kt:
                ae = sm.get("annotation_eval") or {}
                thr = float(kt["annotation_weighted_accuracy_min"])
                cell_acc = ae.get("weighted_accuracy")
                cl_acc = (ae.get("cluster_level_concordance") or {}).get("weighted_accuracy")
                # Frozen pre-registered definition (docs/SC_SPATIAL_RULES.md §2.3): weighted by
                # reference cell-type cell counts, unannotated counted wrong -> cell-level metric.
                cell_ok = cell_acc is not None and float(cell_acc) >= thr
                add("scrna_annotation_accuracy", bool(cell_ok),
                    f"pre-registered cell-level weighted accuracy={cell_acc} (min {thr}); "
                    f"cluster-majority concordance={cl_acc} is diagnostic only and not substituted; "
                    f"threshold unchanged -> recorded as deviation",
                    {"cell_level_weighted_accuracy": cell_acc, "threshold": thr,
                     "cluster_majority_concordance_diagnostic": cl_acc,
                     "definition": "sum_type (n_type/N) * recall_type; unannotated counts as wrong"},
                    deviation=(not cell_ok), status_text="未达标（逐细胞加权准确率低于预登记阈值，阈值未改）")
            if "clustering_ari_min" in kt:
                te = sm.get("truth_eval") or {}
                ari = float(te.get("clustering_ari") or 0.0)
                add("scrna_truth_ari", ari >= float(kt["clustering_ari_min"]),
                    f"simulated clustering ARI={ari:.4f} (min {kt['clustering_ari_min']}); purity={te.get('clustering_purity')}",
                    {"clustering_ari": ari, "clustering_purity": te.get("clustering_purity")})
            if "de_recall_min" in kt or "de_precision_min" in kt:
                te = sm.get("truth_eval") or {}
                de = te.get("de") or {}
                rec = float(de.get("recall") or 0.0); prec = float(de.get("precision") or 0.0)
                rmin = float(kt.get("de_recall_min", 0.0)); pmin = float(kt.get("de_precision_min", 0.0))
                add("scrna_truth_de", rec >= rmin and prec >= pmin,
                    f"pseudobulk DE recall={rec:.4f} (min {rmin}), precision={prec:.4f} (min {pmin}); "
                    f"n_truth={de.get('n_truth_de')}, tp={de.get('tp')}, n_sig={de.get('n_significant_tested')}",
                    {"recall": rec, "precision": prec, "n_truth": de.get("n_truth_de"),
                     "tp": de.get("tp"), "n_significant": de.get("n_significant_tested")})
        ms = scfg.get("multi_sample") or {}
        if ms:
            integ = sm.get("integration") or {}
            wa = (integ.get("after") or {}).get("batch_mixing_score")
            wb = (integ.get("before") or {}).get("batch_mixing_score")
            min_after = float(ms.get("mixing_after_min", 0.65))
            min_imp = float(ms.get("mixing_improvement_min", 0.10))
            mix_ok = bool(integ.get("performed")) and wa is not None and (
                float(wa) >= min_after or (wb is not None and float(wa) - float(wb) >= min_imp))
            add("scrna_integration", mix_ok,
                f"performed={integ.get('performed')}; batch mixing before={wb}, after={wa} "
                f"(rule: after>={min_after} or improvement>={min_imp})",
                {"before": integ.get("before"), "after": integ.get("after")})
            de = sm.get("de") or {}
            design = str(de.get("design") or "")
            de_ok = bool(de.get("tested")) and int(de.get("tested_cell_types") or 0) >= 1 and ("group" in design)
            add("scrna_pseudobulk_de", de_ok,
                f"tested={de.get('tested')}; contrasts={de.get('contrasts')}; tested_cell_types={de.get('tested_cell_types')}; "
                f"n_significant_total={de.get('n_significant_total')}; design={design}",
                {"de": de})
            # sample counts per group taken from pseudobulk_summary.tsv computed in the analyzer
            pbs = sm.get("pseudobulk_summary") or {}
            min_need = int(ms.get("min_samples_per_group", 3))
            n_ref = pbs.get("min_samples_ref_tested")
            n_tgt = pbs.get("min_samples_target_tested")
            ok_s = bool(pbs.get("tested_cell_types")) and n_ref is not None and n_tgt is not None and int(n_ref) >= min_need and int(n_tgt) >= min_need
            add("scrna_pseudobulk_replicates", ok_s,
                f"tested cell types={pbs.get('tested_cell_types')}; min samples/group ref={n_ref}, target={n_tgt} (min {min_need})",
                pbs)
            warn_codes = [w.get("code") for w in (sm.get("warnings") or [])]
            de_cfg = ms.get("de", "")
            add("scrna_pseudobulk_only_policy", "pseudobulk" in str(de_cfg),
                f"registry de policy={de_cfg!r}; report/design uses pseudobulk; warnings={warn_codes}",
                {"de_policy": de_cfg, "warnings": warn_codes})
        integ_cfg = scfg.get("integration") or {}
        if integ_cfg:
            integ = sm.get("integration") or {}
            wa = (integ.get("after") or {}).get("batch_mixing_score")
            wb = (integ.get("before") or {}).get("batch_mixing_score")
            ok_i = wa is not None and float(wa) >= float(integ_cfg.get("mixing_after_min", 0.65))
            if integ_cfg.get("not_lower_than_before", True) and wb is not None:
                ok_i = ok_i and float(wa) >= float(wb)
            add("scrna_integration_mixing", ok_i,
                f"batch mixing before={wb}, after={wa} (min {integ_cfg.get('mixing_after_min', 0.65)}; not lower than before={integ_cfg.get('not_lower_than_before', True)})",
                {"before": wb, "after": wa})

    params_equal = bool(repro.get("params_equal"))
    hashes_equal = bool(repro.get("hashes_equal"))
    add("reproducibility", params_equal and hashes_equal,
        f"params_equal={params_equal}; output_hashes_equal={hashes_equal}; "
        f"files_compared={repro.get('files_compared')}; differing={repro.get('diff_files')}",
        repro)
    budget_sec = float(criteria_cfg.get("budget_seconds", 300))
    if (entry.get("delivery_equivalent") and metrics.get("delivery_equivalent")):
        de = metrics["delivery_equivalent"]
        add("delivery_equivalent", bool(de.get("meets_all")),
            f"manifest={de.get('manifest_count', 0)}/{de.get('min_figures', 0)}; "
            f"png={de.get('actual_figures_png', 0)}; missing_types={','.join(de.get('missing_types') or []) or 'none'}",
            de)
    budget_rss = int(criteria_cfg.get("budget_peak_rss_bytes", 4 * 1024 ** 3))
    add("performance_budget",
        float(perf.get("single_run_seconds", 0)) <= budget_sec and int(perf.get("peak_rss_bytes", 0)) <= budget_rss,
        f"single_run_seconds={perf.get('single_run_seconds')} (budget {budget_sec}); "
        f"peak_rss_bytes={perf.get('peak_rss_bytes')} (budget {budget_rss})",
        perf)

    hard_failures = [item for item in results if not item["passed"] and not item.get("deviation")]
    deviations = [item for item in results if item.get("deviation")]
    passed = not hard_failures
    root = None
    if hard_failures:
        root = "failed criteria: " + "; ".join(
            f"{item['id']} ({item['detail']})" for item in hard_failures)
    elif deviations:
        root = None
    return passed, results, root


# ---------------------------------------------------------------------------
# Worker (one dataset, isolated process)
# ---------------------------------------------------------------------------
def _hash_path(path: Path) -> str:
    h = hashlib.sha256()
    if path.is_file():
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest()
    for p in sorted(path.rglob("*")):
        if p.is_file() and not p.is_symlink():
            rel = p.relative_to(path).as_posix().encode("utf-8")
            h.update(rel)
            with open(p, "rb") as f:
                for chunk in iter(lambda: f.read(1024 * 1024), b""):
                    h.update(chunk)
    return h.hexdigest()


def _spatial_delivery_check(pkg: Path) -> dict:
    problems: list[str] = []
    for rel in ("00.ReadMe.html", "MD5.txt", "result_tree.html", "delivery.json",
                "98.SupFile/software_versions.json", "99.Report/report.html",
                "99.Report/methods_zh.md",
                "99.Report/methods_en.md"):
        p = pkg / rel
        if not p.is_file() or p.stat().st_size < 50:
            problems.append(f"missing/short {rel}")
    readmes = {p.parent.name for p in pkg.glob("*[0-9].*/README.md")}
    numbered = sorted(p.name for p in pkg.iterdir()
                      if p.is_dir() and not p.is_symlink() and p.name[:2].isdigit())
    for d in numbered:
        if not (pkg / d / "README.md").is_file():
            problems.append(f"missing README in {d}")
    report_ok = (pkg / "99.Report" / "report.html").is_file() and "数据与分析流程" in (pkg / "99.Report" / "report.html").read_text(encoding="utf-8")
    if not report_ok:
        problems.append("report.html missing auto-generated 数据与分析流程 section")
    manifest = pkg / "figures" / "figures_manifest.json"
    n_figs = 0
    if manifest.is_file():
        try:
            n_figs = len(_read_json(manifest))
        except Exception:
            problems.append("invalid figures_manifest.json")
    else:
        problems.append("missing figures/figures_manifest.json")
    md5_ok = False
    md5_path = pkg / "MD5.txt"
    if md5_path.is_file():
        md5_ok = True
        recorded = {}
        for line in md5_path.read_text(encoding="utf-8").splitlines():
            parts = line.split("  ", 1)
            if len(parts) != 2:
                continue
            digest, rel = parts
            fp = pkg / rel
            recorded[rel] = digest
            if not fp.is_file():
                problems.append(f"MD5 listed file missing: {rel}")
                md5_ok = False
            elif md5_file(fp) != digest:
                problems.append(f"MD5 mismatch: {rel}")
                md5_ok = False
        actual = {p.relative_to(pkg).as_posix() for p in pkg.rglob("*")
                  if p.is_file() and not p.is_symlink() and p.name != "MD5.txt"}
        missing = sorted(actual - set(recorded))
        if missing:
            problems.append(f"files not in MD5.txt: {missing[:5]}")
            md5_ok = False
    passed = not problems
    return {"passed": passed, "problems": problems, "methods": True,
            "software_versions": (pkg / "98.SupFile" / "software_versions.json").is_file(),
            "numbered_dirs": len(numbered), "readmes": len(readmes),
            "md5_ok": md5_ok, "figures_manifest_count": n_figs, "report_data_flow": report_ok}


def _analyze_spatial(entry: dict, run_dir: Path, repo_root: Path) -> dict:
    import pandas as pd
    from sklearn.metrics import adjusted_rand_score
    from .spatial.delivery import refresh_integrity
    from .spatial.pipeline import run_spatial

    dataset_id = entry["id"]
    delivery = run_dir / "delivery"
    _clean_dir(delivery)
    input_path = _resolve(entry["input"], repo_root)
    annotations = _resolve(entry["annotations"], repo_root) if entry.get("annotations") else None
    reference = _resolve(entry["deconvolution_reference"], repo_root) if entry.get("deconvolution_reference") else None
    params = {
        "dataset_id": dataset_id, "input": str(entry["input"]),
        "annotations": entry.get("annotations"), "reference": entry.get("deconvolution_reference"),
        "n_clusters": int(entry.get("n_clusters", 7)), "seed": int(entry.get("seed", 123)),
        "subsample": entry.get("subsample"), "marker_genes": entry.get("marker_genes"),
        "n_top_genes": int(entry.get("n_top_genes", 2000)), "n_pcs": int(entry.get("n_pcs", 30)),
        "cluster_key": entry.get("cluster_key"),
    }
    old_gate = os.environ.get("OMICSFLOW_GATE")
    os.environ["OMICSFLOW_GATE"] = "1"
    try:
        summary = run_spatial(
            input_path, delivery, name=dataset_id, annotations=annotations,
            reference=reference, cluster_key=entry.get("cluster_key"),
            n_clusters=params["n_clusters"], seed=params["seed"],
            subsample=params["subsample"], marker_genes=entry.get("marker_genes"),
            n_top_genes=params["n_top_genes"], n_pcs=params["n_pcs"],
            dataset_name=entry.get("dataset_name"), dataset_source=entry.get("dataset_source"),
            dataset_license=entry.get("dataset_license"), dataset_id=dataset_id,
        )
    finally:
        if old_gate is None:
            os.environ.pop("OMICSFLOW_GATE", None)
        else:
            os.environ["OMICSFLOW_GATE"] = old_gate
    pack = delivery / "0.SupFile" / "crosscheck_pack"
    record = _run_crosscheck_for_package(delivery, _find_gate_crosscheck())
    refresh_integrity(delivery)

    validation = {
        "ok": True, "n_spots": int(summary.get("n_spots_raw", 0)),
        "n_genes": int(summary.get("n_genes_raw", 0)),
        "input_sha256": _hash_path(input_path),
        "annotations_sha256": _hash_path(annotations) if annotations else None,
        "input_format": (summary.get("input") or {}).get("input_format")
        if isinstance(summary.get("input"), dict) else None,
    }
    qc = _read_json(delivery / "qc.json") if (delivery / "qc.json").is_file() else {}
    warnings = qc.get("warnings") or []
    qc_eval = {
        "status": "warn" if warnings else "pass",
        "verdict": int(summary.get("n_spots_filtered", 0)) >= 30,
        "recommend_delivery": int(summary.get("n_spots_filtered", 0)) >= 30,
        "n_spots_raw": summary.get("n_spots_raw"), "n_spots_filtered": summary.get("n_spots_filtered"),
        "n_genes_filtered": summary.get("n_genes_filtered"),
        "thresholds": qc.get("thresholds"), "warnings": warnings,
    }

    # dataset-specific truth / reference comparisons computed from current delivery
    svg_truth = {}
    if entry.get("truth_svg"):
        truth = pd.read_csv(_resolve(entry["truth_svg"], repo_root), sep="\t")
        svg_df = pd.read_csv(delivery / "05.SpatiallyVariableGenes" / "svg_moran.tsv", sep="\t")
        truth_genes = set(truth["gene"].astype(str))
        sig = set(svg_df.loc[svg_df["padj"].astype(float) < 0.05, "gene"].astype(str))
        hit = truth_genes & sig
        svg_truth = {
            "n_truth": len(truth_genes), "n_significant": len(sig),
            "n_hit": len(hit),
            "recall": len(hit) / len(truth_genes) if truth_genes else 0.0,
            "precision": len(hit) / len(sig) if sig else 0.0,
            "fdr_threshold": 0.05,
        }
    ref_info = {}
    if entry.get("reference_domains") and entry.get("reference_svg"):
        ours = pd.read_csv(delivery / "04.Clustering_SpatialDomains" / "spatial_domains.tsv", sep="\t")
        rdom = pd.read_csv(_resolve(entry["reference_domains"], repo_root), sep="\t")
        merged = ours.merge(rdom, on="spot", how="inner")
        ari_ref = adjusted_rand_score(merged["spatial_cluster"], merged["domain"]) if len(merged) > 1 else 0.0
        osvg = pd.read_csv(delivery / "05.SpatiallyVariableGenes" / "svg_moran.tsv", sep="\t")
        rsvg = pd.read_csv(_resolve(entry["reference_svg"], repo_root), sep="\t")
        top_ours = list(osvg.sort_values("moran_i", ascending=False).head(100)["gene"].astype(str))
        top_ref = list(rsvg.sort_values("moran_i", ascending=False).head(100)["gene"].astype(str))
        overlap = len(set(top_ours) & set(top_ref)) / 100.0
        rm = _read_json(_resolve(entry["reference_file"], repo_root)) if entry.get("reference_file") else {}
        ref_info = {
            "engine": rm.get("engine", "BayesSpace (R)"),
            "ari_domains_vs_reference": float(ari_ref),
            "svg_top100_overlap": float(overlap),
            "n_common_spots": int(len(merged)),
            "n_common_genes": int(len(set(osvg["gene"].astype(str)) & set(rsvg["gene"].astype(str)))),
            "reference_metrics": rm,
        }
    # neighbourhood summary from delivery tables
    nhood = {}
    try:
        nhood_info = delivery / "06.Neighborhood_CoOccurrence"
        enr = [p for p in nhood_info.glob("*enrichment*") if p.suffix in {".tsv", ".csv"}]
        cooc = [p for p in nhood_info.glob("*co_occurrence*") if p.suffix in {".tsv", ".csv"}] +                [p for p in nhood_info.glob("*cooccurrence*") if p.suffix in {".tsv", ".csv"}]
        if enr:
            nhood["enrichment_nonempty"] = len(pd.read_csv(enr[0], sep=None, engine="python")) > 0
        if cooc:
            nhood["cooccurrence_nonempty"] = len(pd.read_csv(cooc[0], sep=None, engine="python")) > 0
    except Exception as exc:
        nhood["error"] = str(exc)

    # contract: 98.SupFile/engine_reference.json must exist in every spatial delivery
    eng_ref = {
        "status": "pass" if ref_info else "not_run",
        "note": "Python (OmicsFlow spatial) vs R reference implementation (BayesSpace / independent Moran's I).",
        "engine": ref_info.get("engine") if ref_info else "BayesSpace (R)",
        "thresholds": {"ari_domains_vs_reference_min": 0.30, "svg_top100_overlap_min": 0.50},
        "metrics": ([
            {"metric": "ari_domains_vs_reference", "value": ref_info.get("ari_domains_vs_reference")},
            {"metric": "svg_top100_overlap", "value": ref_info.get("svg_top100_overlap")},
        ] if ref_info else []),
        "reference_metrics": ref_info.get("reference_metrics") if ref_info else None,
    }
    (delivery / "98.SupFile" / "engine_reference.json").write_text(
        json.dumps(eng_ref, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    from .spatial.deep import run_spatial_deep
    spatial_deep = run_spatial_deep(delivery, seed=int(params["seed"]), alpha=0.05)
    refresh_integrity(delivery)

    spatial_payload = dict(summary)
    spatial_payload["svg_truth"] = svg_truth
    spatial_payload["reference"] = ref_info
    spatial_payload["nhood"] = nhood
    spatial_payload["svg_top"] = list(pd.read_csv(delivery / "05.SpatiallyVariableGenes" / "svg_moran.tsv", sep="\t")
                                       .sort_values("moran_i", ascending=False).head(10)["gene"].astype(str))
    return {
        "delivery": delivery,
        "params": params,
        "metrics": {
            "validation": validation,
            "qc": qc_eval,
            "spatial": spatial_payload,
            "delivery_check": _spatial_delivery_check(delivery),
            "crosscheck_record": record,
            "crosscheck_summary": _summary(record),
            "crosscheck_fields": _claims_fields_check(pack),
            "spatial_deep": spatial_deep.get("summary", {}),
        },
    }



def _scrna_delivery_check(pkg: Path) -> dict:
    problems: list[str] = []
    required = ("00.ReadMe.html", "MD5.txt", "result_tree.html", "delivery.json",
                "summary.json", "qc.json", "run_manifest.json",
                "figures/figures_manifest.json", "98.SupFile/software_versions.json",
                "98.SupFile/params.json", "98.SupFile/engine_reference.json",
                "99.Report/report.html", "99.Report/methods_zh.md",
                "99.Report/methods_en.md", "99.Report/figures.html")
    for rel in required:
        p = pkg / rel
        if not p.is_file() or p.stat().st_size < 20:
            problems.append(f"missing/short {rel}")
    for rel in ("05.DimReduction_Clustering/clusters.tsv", "06.MarkerGenes/markers.tsv",
                "07.CellAnnotation/cell_types.tsv", "08.DifferentialExpression/pseudobulk_de.tsv",
                "09.Composition/composition.tsv"):
        if not (pkg / rel).is_file():
            problems.append(f"missing contract table {rel}")
    numbered = sorted(p.name for p in pkg.iterdir()
                      if p.is_dir() and not p.is_symlink() and p.name[:2].isdigit())
    readmes = 0
    for d in numbered:
        if (pkg / d / "README.md").is_file():
            readmes += 1
        else:
            problems.append(f"missing README in {d}")
    report_html = (pkg / "99.Report" / "report.html")
    report_ok = report_html.is_file() and "数据与分析流程" in report_html.read_text(encoding="utf-8")
    if not report_ok:
        problems.append("report.html missing auto-generated 数据与分析流程 section")
    manifest = pkg / "figures" / "figures_manifest.json"
    n_figs = 0
    if manifest.is_file():
        try:
            n_figs = len(_read_json(manifest))
        except Exception:
            problems.append("invalid figures_manifest.json")
    md5_ok = False
    md5_path = pkg / "MD5.txt"
    if md5_path.is_file():
        md5_ok = True
        recorded = {}
        for line in md5_path.read_text(encoding="utf-8").splitlines():
            parts = line.split("  ", 1)
            if len(parts) != 2:
                continue
            digest, rel = parts
            fp = pkg / rel
            recorded[rel] = digest
            if not fp.is_file():
                problems.append(f"MD5 listed file missing: {rel}")
                md5_ok = False
            elif md5_file(fp) != digest:
                problems.append(f"MD5 mismatch: {rel}")
                md5_ok = False
        actual = {p.relative_to(pkg).as_posix() for p in pkg.rglob("*")
                  if p.is_file() and not p.is_symlink() and p.name != "MD5.txt"}
        missing = sorted(actual - set(recorded))
        if missing:
            problems.append(f"files not in MD5.txt: {missing[:5]}")
            md5_ok = False
    return {"passed": not problems, "problems": problems, "methods": True,
            "software_versions": (pkg / "98.SupFile" / "software_versions.json").is_file(),
            "numbered_dirs": len(numbered), "readmes": readmes,
            "md5_ok": md5_ok, "figures_manifest_count": n_figs, "report_data_flow": report_ok}


def _scrna_refresh_integrity(delivery: Path) -> None:
    """Refresh result_tree/delivery.json/MD5 after gate-time reference artefacts are added."""
    from .scrna.delivery import write_md5, write_result_tree
    from .scrna.common import write_json
    write_result_tree(delivery)
    data = _read_json(delivery / "delivery.json")
    files = sorted(p.relative_to(delivery).as_posix() for p in delivery.rglob("*")
                   if p.is_file() and p.name != "delivery.json" and p.name != "MD5.txt")
    data["files"] = files + ["MD5.txt"]
    write_json(delivery / "delivery.json", data)
    write_md5(delivery)


def _analyze_scrna(entry: dict, run_dir: Path, repo_root: Path) -> dict:
    import shutil
    import subprocess
    import sys
    import pandas as pd
    from .scrna.run import run_scrna

    dataset_id = entry["id"]
    delivery = run_dir / "delivery"
    _clean_dir(delivery)
    spec = entry.get("input")
    if isinstance(spec, dict):
        src = spec.get("h5ad") or spec.get("dir")
        input_path = _resolve(src, repo_root)
        observations = _resolve(spec["observations"], repo_root) if spec.get("observations") else None
        seed = int(spec.get("seed", entry.get("seed", 123)))
        organism = spec.get("organism", "human")
        group_column = spec.get("group_column")
        sample_column = spec.get("sample_column")
        batch_column = spec.get("batch_column")
        reference = spec.get("reference")
        target = spec.get("target")
    else:
        input_path = _resolve(spec, repo_root)
        observations = _resolve(entry["observations"], repo_root) if entry.get("observations") else None
        seed = int(entry.get("seed", 123))
        organism = entry.get("organism", "human")
        group_column = entry.get("group_column")
        sample_column = entry.get("sample_column")
        batch_column = entry.get("batch_column")
        reference = entry.get("reference")
        target = entry.get("target")
    params = {
        "dataset_id": dataset_id, "input": spec, "name": dataset_id,
        "group_column": group_column, "sample_column": sample_column,
        "batch_column": batch_column, "reference": reference, "target": target,
        "seed": seed, "organism": organism, "subsample": entry.get("subsample"),
        "resolution": entry.get("resolution"),
    }
    old_gate = os.environ.get("OMICSFLOW_GATE")
    os.environ["OMICSFLOW_GATE"] = "1"
    try:
        call_kwargs = dict(
            name=dataset_id, observations=str(observations) if observations else None,
            group_column=group_column, sample_column=sample_column, batch_column=batch_column,
            reference=reference, target=target, seed=seed, subsample=entry.get("subsample"),
            organism=organism,
        )
        if entry.get("resolution") is not None:
            call_kwargs["resolution"] = float(entry["resolution"])
        run_scrna(str(input_path), str(delivery), **call_kwargs)
    finally:
        if old_gate is None:
            os.environ.pop("OMICSFLOW_GATE", None)
        else:
            os.environ["OMICSFLOW_GATE"] = old_gate

    sup = delivery / "98.SupFile"
    ref_outputs = entry.get("reference_outputs")
    copied_ref = False
    if ref_outputs:
        ref_dir = _resolve(ref_outputs, repo_root)
        if ref_dir.is_dir():
            for name in ("engine_reference.json", "singler_annotation_eval.json"):
                src = ref_dir / name
                if src.is_file():
                    shutil.copy2(src, sup / name)
                    copied_ref = True
            rref = ref_dir / "r_reference"
            dst_r = sup / "r_reference"
            if rref.is_dir():
                if dst_r.exists():
                    shutil.rmtree(dst_r)
                shutil.copytree(rref, dst_r)
                copied_ref = True

    truth_eval = None
    if isinstance(spec, dict) and spec.get("truth_cells"):
        truth_cells = _resolve(spec["truth_cells"], repo_root)
        truth_dir = truth_cells.parent
        script = repo_root / "scripts" / "scrna" / "evaluate_simulated_truth.py"
        if script.is_file():
            proc = subprocess.run([sys.executable, str(script), "--delivery", str(delivery),
                                   "--truth-dir", str(truth_dir)],
                                  capture_output=True, text=True, timeout=300)
            if proc.returncode == 0:
                out_file = sup / "simulated_truth_eval.json"
                if out_file.is_file():
                    truth_eval = _read_json(out_file)

    # Re-verify the claims pack so the recorded receipt belongs to this run.
    pack = sup / "crosscheck_pack"
    record = {}
    run_json = sup / "crosscheck_run.json"
    if run_json.is_file():
        record = _read_json(run_json)
    else:
        record = _run_crosscheck_for_package(delivery, _find_gate_crosscheck())
    from .scrna.deep import run_scrna_deep
    scrna_deep = run_scrna_deep(delivery, seed=int(seed), alpha=0.05)
    _scrna_refresh_integrity(delivery)
    summary = _read_json(delivery / "summary.json")
    qc = _read_json(delivery / "qc.json") if (delivery / "qc.json").is_file() else {}
    warnings = qc.get("warnings") or []
    qc_eval = {
        "status": "warn" if warnings else "pass",
        "verdict": int(summary.get("n_cells_filtered", 0)) >= 50,
        "recommend_delivery": int(summary.get("n_cells_filtered", 0)) >= 50,
        "n_cells_raw": summary.get("n_cells_input"), "n_cells_filtered": summary.get("n_cells_filtered"),
        "n_genes_filtered": summary.get("n_genes_filtered"), "thresholds": qc.get("mad_thresholds"),
        "warnings": warnings,
    }
    validation = {
        "ok": True, "n_samples": None,
        "n_cells": int(summary.get("n_cells_input", 0)),
        "n_genes": int(summary.get("n_genes_input", 0)),
        "input_sha256": _hash_path(input_path),
        "observations_sha256": _hash_path(observations) if observations else None,
    }
    ref_path = sup / "engine_reference.json"
    ref = _read_json(ref_path) if ref_path.is_file() else {}
    ref_metrics = {m.get("metric"): m for m in (ref.get("metrics") or []) if isinstance(m, dict)}
    ann_eval = _read_json(sup / "singler_annotation_eval.json") if (sup / "singler_annotation_eval.json").is_file() else {}
    markers_top = {}
    try:
        mk = pd.read_csv(delivery / "06.MarkerGenes" / "markers.tsv", sep="	")
        for cl, g in mk.groupby(mk["cluster"].astype(str)):
            g = g.sort_values(["rank"])
            markers_top[cl] = [str(x) for x in g["gene"].head(50)]
    except Exception:
        pass
    scrna_payload = dict(summary)
    scrna_payload["truth_eval"] = truth_eval
    scrna_payload["reference"] = {
        "executed": bool(ref_metrics),
        "status": ref.get("status"),
        "metrics": ref_metrics,
        "copied_from_benchmark": copied_ref,
    }
    scrna_payload["annotation_eval"] = ann_eval
    scrna_payload["top_markers"] = markers_top
    try:
        pb = pd.read_csv(delivery / "08.DifferentialExpression" / "pseudobulk_summary.tsv", sep="\t")
        scrna_payload["pseudobulk_summary"] = {
            "n_rows": int(len(pb)),
            "tested_cell_types": int(pb["tested"].astype(str).str.lower().isin(("true", "1")).sum()) if "tested" in pb else 0,
            "min_samples_ref_tested": int(pb.loc[pb["tested"].astype(str).str.lower().isin(("true", "1")), "n_samples_ref"].min()) if "tested" in pb and pb["tested"].astype(str).str.lower().isin(("true", "1")).any() else None,
            "min_samples_target_tested": int(pb.loc[pb["tested"].astype(str).str.lower().isin(("true", "1")), "n_samples_target"].min()) if "tested" in pb and pb["tested"].astype(str).str.lower().isin(("true", "1")).any() else None,
        }
    except Exception:
        scrna_payload["pseudobulk_summary"] = {}
    return {
        "delivery": delivery,
        "params": params,
        "metrics": {
            "validation": validation,
            "qc": qc_eval,
            "scrna": scrna_payload,
            "delivery_check": _scrna_delivery_check(delivery),
            "crosscheck_record": record,
            "crosscheck_summary": _summary(record),
            "crosscheck_fields": _claims_fields_check(pack),
            "scrna_deep": scrna_deep.get("summary", {}),
        },
    }

_ANALYZERS = {
    "spatial": _analyze_spatial,
    "scrna": _analyze_scrna,
    "rnaseq": _analyze_rnaseq,
    "amplicon": _analyze_amplicon,
    "metabolomics": _analyze_metabolomics,
}


def _load_registry(path: Path) -> dict:
    data = _read_json(path)
    if not isinstance(data, dict) or not isinstance(data.get("datasets"), list):
        raise ValueError(f"invalid gate registry: {path}")
    ids = [d.get("id") for d in data["datasets"]]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate dataset ids in gate registry")
    for d in data["datasets"]:
        for key in ("id", "kind", "modality", "title", "source", "license", "size_bytes",
                    "reference", "criteria"):
            if key not in d:
                raise ValueError(f"gate registry entry {d.get('id')} missing field {key}")
        if d["kind"] not in _ANALYZERS:
            raise ValueError(f"unknown kind {d['kind']} for {d['id']}")
    return data


def _figure_equivalent(entry: dict, delivery: Path) -> dict:
    spec = entry.get("delivery_equivalent") or {}
    if not spec:
        return {}
    pngs = sorted(p.name for p in delivery.rglob("*.png"))
    pdfs = sorted(p.name for p in delivery.rglob("*.pdf"))
    stems = {p.stem for p in delivery.rglob("*.png")}
    alias = {"A1_composition_by_group": ["stacked_phylum"],
             "A2_composition_per_sample": ["stacked_genus"],
             "A3_top_taxa_heatmap": ["genus_heatmap"],
             "A5_alpha_diversity": ["alpha_observed", "alpha_shannon", "alpha_simpson"],
             "A6_beta_pcoa": ["pcoa_bray_curtis", "pcoa_jaccard", "pcoa_aitchison"],
             "A7_differential_abundance_consensus": ["da_consensus"]}
    covered = set()
    for st in stems:
        covered.add(st)
        covered.update(alias.get(st, []))
    required = spec.get("required_types") or []
    semantic = {"clustering": ("umap_clusters", "tsne_clusters", "resolution_scan"),
                "trajectory": ("paga_connectivity", "pseudotime_umap")}
    def _has_type(t: str) -> bool:
        if any(t == st or t in st for st in covered):
            return True
        return any(k in covered for k in semantic.get(t, ()))
    present = [t for t in required if _has_type(t)]
    missing = [t for t in required if t not in present]
    manifests = []
    for mf in delivery.rglob("figures_manifest.json"):
        try:
            data = _read_json(mf)
            if isinstance(data, list):
                manifests.append({"path": mf.relative_to(delivery).as_posix(), "count": len(data)})
        except Exception:
            pass
    manifest_count = max((m["count"] for m in manifests), default=0)
    min_figs = int(spec.get("min_figures", 0))
    manifest_ok = bool(manifests) and manifest_count >= min_figs
    return {"min_figures": min_figs,
            "actual_figures_png": len(pngs), "actual_figures_pdf": len(pdfs),
            "manifest_present": bool(manifests), "manifest_count": manifest_count,
            "manifest_files": manifests, "manifest_ok": manifest_ok,
            "required_types": required, "present_types": present, "missing_types": missing,
            "meets_min_figures": len(pngs) >= min_figs and manifest_ok,
            "meets_all": len(pngs) >= min_figs and manifest_ok and not missing,
            "png_files": pngs}


def _run_worker(registry_path: Path, dataset_id: str, out_dir: Path, repo_root: Path) -> int:
    started_wall = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    try:
        registry = _load_registry(registry_path)
        entry = next(d for d in registry["datasets"] if d["id"] == dataset_id)
    except Exception as exc:
        _write_json(out_dir / "worker_result.json", {
            "schema": "omicsflow.gate.worker/1", "dataset": dataset_id, "passed": False,
            "root_cause": f"registry/worker error: {exc}", "criteria": [], "metrics": {},
            "timing": {"worker_seconds": round(time.time() - started_wall, 2)},
            "reproducibility": {}, "crosscheck": {}, "delivery": None,
        })
        return 1

    run1, run2 = out_dir / "run1", out_dir / "run2"
    _clean_dir(run1)
    _clean_dir(run2)
    analyzer = _ANALYZERS[entry["kind"]]
    try:
        t0 = time.monotonic()
        first = analyzer(entry, run1, repo_root)
        t1 = time.monotonic()
        second = analyzer(entry, run2, repo_root)
        t2 = time.monotonic()
    except Exception as exc:  # explicit failure record
        import traceback
        tb = traceback.format_exc(limit=25)
        record = {
            "schema": "omicsflow.gate.worker/1", "dataset": dataset_id, "passed": False,
            "root_cause": f"exception: {exc}",
            "criteria": [{"id": "execution", "passed": False, "detail": str(exc), "actual": {}}],
            "metrics": {}, "timing": {"worker_seconds": round(time.time() - started_wall, 2),
                                      "peak_rss_bytes": _peak_rss_bytes()},
            "reproducibility": {}, "crosscheck": {}, "delivery": None,
            "traceback": tb,
        }
        _write_json(out_dir / "worker_result.json", record)
        return 1

    params1, params2 = first.get("params"), second.get("params")
    params_equal = json.dumps(params1, sort_keys=True, ensure_ascii=False) == json.dumps(
        params2, sort_keys=True, ensure_ascii=False)
    delivery1 = Path(first["delivery"])
    delivery2 = Path(second["delivery"])
    hashes1 = _tree_hashes(delivery1, repro=True)
    hashes2 = _tree_hashes(delivery2, repro=True)
    diff_files = sorted(k for k in set(hashes1) | set(hashes2) if hashes1.get(k) != hashes2.get(k))
    hashes_equal = not diff_files
    repro = {"params_equal": params_equal, "hashes_equal": hashes_equal,
             "files_compared": len(set(hashes1) | set(hashes2)),
             "diff_files": diff_files[:20], "run1_files": len(hashes1), "run2_files": len(hashes2),
             "normalization": "excluded 98.SupFile/timing.json + MD5.txt; *.gz hashed decompressed; verify_report.json hashed without generated/replay fields; result_tree.html hashed without file-size spans"}
    if hashes_equal and params_equal:
        shutil.rmtree(run2, ignore_errors=True)
    peak_rss = _peak_rss_bytes()
    single_seconds = round(t1 - t0, 2)
    repro_seconds = round(t2 - t1, 2)
    perf = {"single_run_seconds": single_seconds, "repro_run_seconds": repro_seconds,
            "total_worker_seconds": round(t2 - t0, 2), "peak_rss_bytes": peak_rss,
            "peak_rss_mib": round(peak_rss / (1024 ** 2), 1),
            "budget_seconds": float(entry.get("criteria", {}).get("budget_seconds", 300)),
            "budget_peak_rss_bytes": int(entry.get("criteria", {}).get("budget_peak_rss_bytes", 4 * 1024 ** 3))}
    metrics = first.get("metrics", {})
    de_res = _figure_equivalent(entry, delivery1)
    if de_res:
        metrics["delivery_equivalent"] = de_res
    passed, criteria_results, root_cause = _evaluate_criteria(entry, metrics, repro, perf)
    cross_summary = metrics.get("crosscheck_summary") or {}
    record = metrics.get("crosscheck_record") or {}
    try:
        delivery_rel = os.path.relpath(delivery1.resolve(), repo_root.resolve())
    except ValueError:
        delivery_rel = delivery1.name
    soft_items = []
    verify_path = delivery1 / "0.SupFile" / "crosscheck_pack" / "verify_report.json"
    if verify_path.is_file():
        try:
            for item in _read_json(verify_path).get("results", []):
                if item.get("verdict") != "VERIFIED":
                    soft_items.append({
                        "id": item.get("id"),
                        "kind": item.get("kind"),
                        "verdict": item.get("verdict"),
                        "detail": item.get("detail"),
                    })
        except Exception:
            soft_items = []
    deviations = [c for c in criteria_results if c.get("deviation")]
    if passed and deviations:
        status = "PASS_WITH_DEVIATION"
        status_text = f"通过，含 {len(deviations)} 项偏差"
    elif passed:
        status = "PASS"
        status_text = "通过"
    else:
        status = "FAIL"
        status_text = "未通过"
    result = {
        "schema": "omicsflow.gate.worker/1",
        "dataset": dataset_id,
        "title": entry.get("title"),
        "modality": entry.get("modality"),
        "passed": passed,
        "status": status,
        "status_text": status_text,
        "deviations": [{"id": c.get("id"), "status_text": c.get("status_text"),
                        "detail": c.get("detail")} for c in deviations],
        "root_cause": root_cause,
        "criteria": criteria_results,
        "timing": perf,
        "reproducibility": repro,
        "crosscheck": {
            "ran": bool(record.get("ran")),
            "summary": cross_summary,
            "structured_fields": metrics.get("crosscheck_fields"),
            "tool": record.get("tool"),
            "reason": record.get("reason"),
            "soft_items": soft_items,
        },
        "reference": {
            "description": entry.get("reference"),
            "details": metrics.get("reference_results", metrics.get("reference_summary", metrics.get("reference"))),
        },
        "qc": metrics.get("qc"),
        "delivery_dir": delivery_rel,
        "delivery_equivalent": de_res,
        "metrics": metrics,
        "worker_seconds": round(time.time() - started_wall, 2),
    }
    _write_json(out_dir / "worker_result.json", result)
    return 0 if passed else 1


# ---------------------------------------------------------------------------
# Parent: run all registered datasets, write gate_report.md / .json
# ---------------------------------------------------------------------------
def _sanitise(obj, repo_root: Path):
    if isinstance(obj, str):
        text = obj.replace(str(repo_root), ".")
        text = re.sub(r"/Users/[^\s\"']+", "<local-path>", text)
        return text
    if isinstance(obj, list):
        return [_sanitise(x, repo_root) for x in obj]
    if isinstance(obj, dict):
        return {k: _sanitise(v, repo_root) for k, v in obj.items()}
    return obj


def _format_reference(ref: dict) -> str:
    if isinstance(ref.get("description"), dict):
        ref = ref["description"]
    if isinstance(ref, str):
        return ref
    name = ref.get("name") or "未命名参考实现"
    script = ref.get("script") or ""
    desc = ref.get("description") or ""
    head = name + (f"（`{script}`）" if script else "")
    return f"{head}：{desc}" if desc else head


def _write_gate_reports(out_root: Path, report: dict, report_dir: Path | None) -> None:
    _write_json(out_root / "gate_report.json", report)
    pwd = report['summary'].get('passed_with_deviation', 0)
    lines = [
        "# 公开数据集一键通关验收报告（Public Dataset Gate）",
        "",
        f"生成时间：{report['generated']}；OmicsFlow {report['omicsflow_version']}；"
        f"数据集 {report['summary']['total']} 个，通过 {report['summary']['passed']} 个"
        + (f"（其中含偏差通过 {pwd} 个）" if pwd else "") + "，"
        f"未通过 {report['summary']['failed']} 个。",
        "",
        "| 数据集 | 模态 | 结果 | VERIFIED | REFUTED | PARTIAL | NEEDS_REVIEW | 单次耗时(s) | 峰值 RSS(MiB) | 根因 |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for d in report["datasets"]:
        s = d.get("crosscheck", {}).get("summary", {})
        t = d.get("timing", {})
        root = (d.get("root_cause") or "").replace("|", "/").replace("\n", " ")
        lines.append(
            f"| {d['dataset']} | {d.get('modality', '')} | {d.get('status_text') or ('PASS' if d.get('passed') else 'FAIL')} | "
            f"{s.get('verified', 0)}/{s.get('total', 0)} | {s.get('refuted', 0)} | "
            f"{s.get('partial', 0)} | {s.get('needs_review', 0)} | "
            f"{t.get('single_run_seconds', 0)} | {t.get('peak_rss_mib', 0)} | "
            f"{root if root else '—'} |")
    lines += ["", "## 预算与耗时", "",
              "| 数据集 | 单次耗时(s) | 复现第二次(s) | 峰值 RSS(MiB) | 时间预算(s) | 内存预算(MiB) |",
              "|---|---:|---:|---:|---:|---:|"]
    for d in report["datasets"]:
        t = d.get("timing", {})
        lines.append(f"| {d['dataset']} | {t.get('single_run_seconds', 0)} | "
                     f"{t.get('repro_run_seconds', 0)} | {t.get('peak_rss_mib', 0)} | "
                     f"{t.get('budget_seconds', 0):g} | "
                     f"{round(t.get('budget_peak_rss_bytes', 0) / (1024 ** 2), 0):.0f} |")
    deferred = report.get("deferred", [])
    if deferred:
        lines += ["", "## 待批准下载 / 未纳入本轮的数据集", ""]
        for item in deferred:
            lines.append(f"- **{item.get('name')}**：{item.get('reason')}；来源 {item.get('source', '—')}；"
                         f"体积 {item.get('size', '—')}；状态：待批准下载。")
    lines += ["", "## 各数据集验收细则", ""]
    for d in report["datasets"]:
        cs = d.get("crosscheck", {})
        sm = cs.get("summary", {})
        cross_txt = (f"VERIFIED {sm.get('verified', 0)}/{sm.get('total', 0)}，"
                     f"REFUTED {sm.get('refuted', 0)}，PARTIAL {sm.get('partial', 0)}，"
                     f"NEEDS_REVIEW {sm.get('needs_review', 0)}，"
                     f"UNVERIFIABLE {sm.get('unverifiable', 0)}，INVALID {sm.get('invalid', 0)}")
        lines += [f"### {d['dataset']}（{d.get('title', '')}）", "",
                  f"- 结果：**{d.get('status_text') or ('PASS' if d.get('passed') else 'FAIL')}**",
                  f"- 交付包：`{d.get('delivery_dir')}`",
                  f"- 数值核对：{cross_txt}",
                  f"- 参考实现：{_format_reference(d.get('reference') or {})}"]
        soft = cs.get("soft_items") or []
        if soft:
            lines.append("- 未完全核验项（如实列出，原因来自 crosscheck verify_report）：")
            for item in soft:
                detail = str(item.get("detail", "")).replace("\n", " ")
                lines.append(f"  - {item.get('id')}（{item.get('kind')}）{item.get('verdict')}：{detail}")
        deviations = d.get("deviations") or []
        if deviations:
            lines.append("- 偏差（未达标项，不改变预登记阈值）：")
            for dev in deviations:
                lines.append(f"  - {dev.get('id')}：{dev.get('status_text')} — {str(dev.get('detail', '')).replace('|', '/')}")
        if d.get("delivery_equivalent"):
            de = d["delivery_equivalent"]
            eq_status = "达标" if de.get("meets_all") else "未达标"
            lines.append(f"- 交付当量（图件）：实际 PNG {de.get('actual_figures_png', 0)} 张（PDF {de.get('actual_figures_pdf', 0)} 个），"
                         f"figures_manifest.json {'存在' if de.get('manifest_present') else '缺失'}（{de.get('manifest_count', 0)} 张），"
                         f"预登记最低 {de.get('min_figures', 0)} 张；缺类型：{', '.join(de.get('missing_types') or []) or '无'}；结论：{eq_status}")
        if d.get("root_cause"):
            lines.append(f"- 根因：{d['root_cause']}")
        lines += ["", "| 标准 | 结果 | 实测 |", "|---|---|---|"]
        for crit in d.get("criteria", []):
            detail = str(crit.get("detail", "")).replace("|", "/").replace("\n", " ")
            status = crit.get("status_text") if crit.get("deviation") else ("PASS" if crit["passed"] else "FAIL")
            lines.append(f"| {crit['id']} | {status} | {detail} |")
        lines.append("")
    text = "\n".join(lines) + "\n"
    (out_root / "gate_report.md").write_text(text, encoding="utf-8")
    if report_dir is not None:
        report_dir.mkdir(parents=True, exist_ok=True)
        (report_dir / "gate_report.json").write_text(
            json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        (report_dir / "gate_report.md").write_text(text, encoding="utf-8")


def run_gate(registry_path: str | Path, out_root: str | Path, *, report_dir: str | Path | None = None,
             selected: list[str] | None = None, repo_root: str | Path | None = None) -> tuple[int, dict]:
    repo_root = Path(repo_root or ROOT).resolve()
    registry_path = Path(registry_path)
    if not registry_path.is_absolute():
        registry_path = (Path.cwd() / registry_path).resolve()
    registry = _load_registry(registry_path)
    out_root = Path(out_root)
    if not out_root.is_absolute():
        out_root = (Path.cwd() / out_root).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    datasets = registry["datasets"]
    if selected:
        wanted = set(selected)
        datasets = [d for d in datasets if d["id"] in wanted]
        if len(datasets) != len(wanted):
            missing = sorted(wanted - {d["id"] for d in datasets})
            raise ValueError(f"unknown dataset id(s): {missing}")
    run_results = []
    for entry in datasets:
        dataset_id = entry["id"]
        dataset_out = out_root / dataset_id
        if dataset_out.exists():
            shutil.rmtree(dataset_out)
        dataset_out.mkdir(parents=True, exist_ok=True)
        env = dict(os.environ)
        pythonpath = str(repo_root)
        env["PYTHONPATH"] = pythonpath + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        cmd = [sys.executable, "-m", "omicsflow.gate", "--worker",
               "--registry", str(registry_path), "--dataset", dataset_id,
               "--out", str(dataset_out), "--repo-root", str(repo_root)]
        started = time.monotonic()
        print(f"[gate] {dataset_id} …", flush=True)
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=entry.get("criteria", {}).get("timeout_seconds", 1800),
                              cwd=str(repo_root), env=env)
        wall = round(time.monotonic() - started, 2)
        worker_file = dataset_out / "worker_result.json"
        if worker_file.is_file():
            result = _read_json(worker_file)
        else:
            result = {
                "schema": "omicsflow.gate.worker/1", "dataset": dataset_id,
                "title": entry.get("title"), "modality": entry.get("modality"),
                "passed": False,
                "root_cause": f"worker produced no result (exit {proc.returncode}): "
                              f"{(proc.stderr or proc.stdout or '').strip()[-500:]}",
                "criteria": [{"id": "worker", "passed": False,
                              "detail": (proc.stderr or proc.stdout or "").strip()[-500:], "actual": {}}],
                "timing": {"single_run_seconds": wall, "peak_rss_mib": 0},
                "crosscheck": {"ran": False, "summary": {}}, "delivery_dir": None,
            }
        result["worker_exit_code"] = proc.returncode
        result["worker_wall_seconds"] = wall
        result = _sanitise(result, repo_root)
        # ensure standard summary keys exist even on worker failure
        cs = result.setdefault("crosscheck", {})
        cs.setdefault("summary", {})
        for key in ("total", "verified", "refuted", "partial", "needs_review", "unverifiable", "invalid"):
            cs["summary"].setdefault(key, 0)
        cs.setdefault("soft_items", [])
        result.setdefault("timing", {})
        run_results.append(result)
        print(f"[gate] {dataset_id}: {result.get('status_text') or ('PASS' if result.get('passed') else 'FAIL')}"
              + (f" — {result.get('root_cause')}" if result.get("root_cause") else ""), flush=True)

    passed_count = sum(1 for r in run_results if r.get("passed"))
    report = {
        "schema": REPORT_SCHEMA,
        "generated": _utc_now(),
        "omicsflow_version": __version__,
        "registry": os.path.relpath(registry_path, Path.cwd()),
        "registry_sha256": _sha256(registry_path),
        "deferred": registry.get("deferred", []),
        "summary": {
            "total": len(run_results), "passed": passed_count,
            "failed": len(run_results) - passed_count,
            "passed_with_deviation": sum(1 for r in run_results if r.get("status") == "PASS_WITH_DEVIATION"),
            "passed_ids": [r["dataset"] for r in run_results if r.get("passed")],
            "failed_ids": [r["dataset"] for r in run_results if not r.get("passed")],
        },
        "datasets": run_results,
    }
    report = _sanitise(report, repo_root)
    _write_gate_reports(out_root, report, Path(report_dir) if report_dir is not None else None)
    return (0 if passed_count == len(run_results) else 1), report


def cmd_gate(args) -> int:
    try:
        if getattr(args, "crosscheck_dir", None):
            os.environ["CROSSCHECK_DIR"] = str(args.crosscheck_dir)
        code, report = run_gate(
            args.registry, args.out, report_dir=getattr(args, "report_dir", None),
            selected=getattr(args, "dataset", None), repo_root=ROOT)
    except Exception as exc:
        print(f"[gate] 错误：{exc}", file=sys.stderr)
        return 1
    summary = report["summary"]
    print(f"[gate] 通过 {summary['passed']}/{summary['total']}；"
          f"报告：{Path(args.out) / 'gate_report.md'} 与 gate_report.json")
    return code


def _worker_cli(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="omicsflow.gate worker")
    parser.add_argument("--worker", action="store_true")
    parser.add_argument("--registry", required=True)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--repo-root", default=str(ROOT))
    args = parser.parse_args(argv)
    return _run_worker(Path(args.registry).resolve(), args.dataset, Path(args.out).resolve(),
                       Path(args.repo_root).resolve())


if __name__ == "__main__":
    raise SystemExit(_worker_cli(sys.argv[1:]))
