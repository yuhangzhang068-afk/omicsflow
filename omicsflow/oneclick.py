"""One-click delivery entry point: matrix + metadata -> design inference -> full package.

Used by ``omicsflow deliver --matrix <counts> --metadata <samplesheet|GSE...> --out <dir>``.
It creates an ephemeral standard project directory (project.yaml / work / results), runs the
full stage pipeline (differential -> enrichment -> deep families -> crosscheck -> report) and
moves the numbered delivery package to ``--out``.  ``project.yaml`` and ``run_manifest.json``
are archived under ``0.SupFile/oneclick/`` so the run remains traceable.
"""

from __future__ import annotations

import csv
import json
import os
import shlex
import shutil
import time
from pathlib import Path

import yaml

from . import __version__
from .deliver import LEVEL_NAMES, refresh
from .errors import OmicsFlowError, Severity
from .geo import fetch_geo_series, suggest_design
from .inputs import Contrast, Design, InputError, read_table
from .package_contract import finalize_package
from .project import EnrichmentSpec, init_project, run_project


class OneClickError(OmicsFlowError, RuntimeError):
    code = "E_ONECLICK"
    severity = Severity.NEEDS_HUMAN
    hint = "确认计数矩阵有基因 ID 列与样本列、样本表有 sample 与分组列；或先运行 `omicsflow geo fetch` 获取表型"


def _matrix_sample_columns(matrix: Path) -> list[str]:
    with matrix.open(encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n")
    delimiter = "\t" if "\t" in header else ","
    cols = [c.strip().strip('"') for c in header.split(delimiter)]
    return [c for c in cols[1:] if c and c not in ("gene_name", "gene_id", "Geneid")]


def _filter_sheet_to_matrix(sheet: Path, matrix_samples: list[str], out_path: Path) -> tuple[Path, int]:
    """Keep only samples present in the count matrix (GEO series often contain extra samples)."""
    delimiter = "\t" if sheet.suffix.lower() in (".tsv", ".tab") else ","
    with sheet.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            return sheet, 0
        fields = reader.fieldnames
        sample_col = "sample" if "sample" in fields else ("geo_accession" if "geo_accession" in fields else fields[0])
        rows = list(reader)
    wanted = set(matrix_samples)
    kept = [row for row in rows if row.get(sample_col, "") in wanted]
    dropped = len(rows) - len(kept)
    if not kept or dropped == 0:
        return sheet, dropped
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in kept:
            writer.writerow(row)
    return out_path, dropped


def _design_from_meta(sheet: Path, *, group_column: str | None, reference: str | None,
                      target: str | None, contrasts_path: str | None, name: str,
                      geo_meta: dict | None = None, batch_column: str | None = None) -> Design:
    rows = read_table(sheet)
    header = list(rows[0].keys())
    id_col = "sample" if "sample" in header else header[0]
    if group_column is None:
        if geo_meta and geo_meta.get("design_suggestions"):
            group_column = geo_meta["design_suggestions"][0]["column"]
        else:
            suggestions = suggest_design(rows)
            group_column = suggestions[0]["column"] if suggestions else None
    if not group_column or group_column not in header:
        raise OneClickError("样本表里找不到可用的分组列；请用 --group-column 指定，例如 --group-column treatment")
    levels: list[str] = []
    for row in rows:
        value = str(row.get(group_column, "")).strip()
        if value and value not in levels:
            levels.append(value)
    if len(levels) < 2:
        raise OneClickError(f"分组列 {group_column} 只有一个水平，无法做差异比较")
    if reference is None:
        if geo_meta:
            for item in geo_meta.get("design_suggestions", []):
                if item["column"] == group_column:
                    reference = item["recommended_reference"]
                    break
        if reference is None:
            low = {v.lower(): v for v in levels}
            control = ("untreated", "control", "ctrl", "vehicle", "healthy", "normal", "wild", "wt", "sham")
            reference = next((low[w] for w in control if w in low), levels[0])
    if reference not in levels:
        raise OneClickError(f"参考水平 {reference!r} 不在分组列 {group_column} 的取值里：{levels}")
    targets = [level for level in levels if level != reference]
    if target:
        if target not in targets:
            raise OneClickError(f"目标水平 {target!r} 不在分组列 {group_column} 的非参考水平里：{targets}")
        targets = [target]
    if contrasts_path:
        data = yaml.safe_load(Path(contrasts_path).read_text(encoding="utf-8"))
        entries = data.get("contrasts", data) if isinstance(data, dict) else data
        contrasts = [
            Contrast(id=str(item.get("id") or f"{item.get('variable', group_column)}_{item['reference']}_{item['target']}"),
                     variable=item.get("variable") or group_column,
                     reference=str(item["reference"]), target=str(item["target"]))
            for item in entries
        ]
    else:
        contrasts = [
            Contrast(id=f"{group_column}_{reference}_{t}".replace(" ", "_"), variable=group_column,
                     reference=reference, target=t)
            for t in targets
        ]
    if batch_column and batch_column not in header:
        raise OneClickError(f"样本表里没有批次/配对列 {batch_column!r}；现有列：{header}")
    return Design(project=name, sample_id_column=id_col, group_column=group_column,
                  levels=levels, batch_column=batch_column, contrasts=contrasts)


def run_oneclick(matrix: str | Path, metadata: str | Path | None = None, *, out: str | Path,
                 group_column: str | None = None, reference: str | None = None,
                 target: str | None = None, contrasts: str | Path | None = None,
                 organism: str = "mouse", alpha: float = 0.1, name: str | None = None,
                 geo: str | None = None, keep_work: bool = False,
                 reproducible: bool = True, palette: str = "default",
                 gene_sets: list[str] | None = None, upstream: Path | None = None,
                 batch_column: str | None = None,
                 gmt: str | Path | None = None) -> dict:
    """Run the complete delivery pipeline from a count matrix and a phenotype table.

    ``metadata`` may be a local CSV/TSV path or a GEO accession (``GSE...``). ``geo`` can
    also pass a GEO accession explicitly; fetched phenotype suggestions then drive the default
    design unless ``group_column``/``contrasts`` override them.
    """
    started = time.time()
    palette = (palette or "default").strip().lower()
    daily_sets = [x.strip().lower() for x in (gene_sets or []) if x and x.strip()]
    if daily_sets:
        os.environ["OMICSFLOW_GENE_SETS"] = ",".join(daily_sets)
    else:
        daily_sets = [x.strip().lower() for x in os.environ.get("OMICSFLOW_GENE_SETS", "").split(",") if x.strip()]
    matrix = Path(matrix)
    if not matrix.is_file():
        raise OneClickError(f"找不到计数矩阵：{matrix}")
    gmt = Path(gmt) if gmt else None
    if gmt is not None and not gmt.is_file():
        raise OneClickError(f"找不到 GMT 文件：{gmt}")
    out = Path(out)
    if out.exists() and any(out.iterdir()):
        if not (out / "delivery.json").is_file():
            raise OneClickError(f"输出目录 {out} 非空且不是交付包；请换一个空目录")
        shutil.rmtree(out)
    tmp_root = out.parent / f".{out.name}.oneclick-build"
    if tmp_root.exists():
        shutil.rmtree(tmp_root)
    project_dir = tmp_root / "project_project"
    geo_meta = None
    sheet_path: Path | None = None
    try:
        if geo:
            geo_dir = tmp_root / "geo"
            geo_meta = fetch_geo_series(geo, geo_dir)
            sheet_path = geo_dir / geo_meta["samplesheet"]
        if metadata is not None:
            meta_text = str(metadata)
            if meta_text.upper().startswith("GSE") and Path(meta_text).suffix == "":
                geo_dir = tmp_root / "geo"
                geo_meta = fetch_geo_series(meta_text, geo_dir)
                sheet_path = geo_dir / geo_meta["samplesheet"]
            else:
                path = Path(metadata)
                if not path.is_file():
                    raise OneClickError(f"找不到样本表：{path}")
                sheet_path = path
        if sheet_path is None:
            raise OneClickError("需要 --metadata <样本表|GSE号> 或 --geo <GSE号>")
        if geo_meta is None and sheet_path.name in ("samplesheet.csv",) and sheet_path.with_name("geo.json").is_file():
            geo_meta = json.loads(sheet_path.with_name("geo.json").read_text(encoding="utf-8"))
        filtered_out = 0
        if geo_meta is not None:
            matrix_samples = _matrix_sample_columns(matrix)
            new_sheet, filtered_out = _filter_sheet_to_matrix(
                sheet_path, matrix_samples, tmp_root / "samplesheet.filtered.csv")
            if filtered_out:
                sheet_path = new_sheet
        name = name or out.name
        design = _design_from_meta(sheet_path, group_column=group_column, reference=reference,
                                   target=target, contrasts_path=str(contrasts) if contrasts else None,
                                   name=name, geo_meta=geo_meta, batch_column=batch_column)
        created = time.strftime("%Y-%m-%d %H:%M:%S %z")
        init_project(project_dir, name=name, counts=matrix, samplesheet=sheet_path, design=design,
                     assume_yes=True,
                     enrichment=EnrichmentSpec(organism=None if gmt else organism,
                                               gmt=f"inputs/{gmt.name}" if gmt else None, min_size=10,
                                               max_size=500, permutations=1000, seed=123, fdr=0.25),
                     created=created, reproducible=reproducible, palette=palette,
                     gene_sets=daily_sets or None)
        if gmt is not None:
            shutil.copy2(gmt, project_dir / "inputs" / gmt.name)
        t_pipeline = time.time()
        manifest = run_project(project_dir)
        pipeline_seconds = round(time.time() - t_pipeline, 2)
        results = project_dir / "results"
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(results), str(out))
        if upstream is not None:
            # read QC, mapping and step records from the FASTQ stage; shown in the report
            shutil.copytree(upstream, out, dirs_exist_ok=True)
        # archive provenance inside the delivery package
        archive = out / "0.SupFile" / "oneclick"
        archive.mkdir(parents=True, exist_ok=True)
        for src in (project_dir / "project.yaml", project_dir / "run_manifest.json"):
            if src.is_file():
                shutil.copy2(src, archive / src.name)
        if (project_dir / "logs" / "run.jsonl").is_file():
            shutil.copy2(project_dir / "logs" / "run.jsonl", archive / "run.jsonl")
        deep_path = out / "0.SupFile" / "deep_manifest.json"
        deep_families: dict = {}
        if deep_path.is_file():
            deep_data = json.loads(deep_path.read_text(encoding="utf-8"))
            deep_families = {k: {"status": v.get("status"), "n_figures": v.get("n_figures", 0),
                                 "n_tables": v.get("n_tables", 0)}
                             for k, v in deep_data.get("families", {}).items()}
        provenance = {
            "schema": "omicsflow.oneclick/1",
            "omicsflow_version": __version__,
            "matrix_name": matrix.name,
            "metadata_source": (str(metadata) if str(metadata).upper().startswith("GSE") and Path(str(metadata)).suffix == ""
                                else Path(str(metadata)).name) if metadata is not None
            else (f"GEO:{geo}" if geo else None),
            "metadata_filtered_out": filtered_out,
            "geo": {k: geo_meta.get(k) for k in ("accession", "source_url", "n_samples", "design_suggestions")}
            if geo_meta else None,
            "design": {
                "group_column": design.group_column,
                "levels": design.levels,
                "contrasts": [{"id": c.id, "reference": c.reference, "target": c.target} for c in design.contrasts],
            },
            "pipeline_seconds": pipeline_seconds,
            "total_seconds": round(time.time() - started, 2),
            "deep": deep_families,
            "deep_enabled": deep_path.is_file(),
            "palette": palette,
            "gene_sets": daily_sets or ["hallmark", "go:cc", "go:mf", "go:bp", "reactome", "wikipathways"],
        }
        if geo_meta:
            (archive / "geo.json").write_text(json.dumps(geo_meta, ensure_ascii=False, indent=2) + "\n",
                                              encoding="utf-8")
        (archive / "oneclick.json").write_text(json.dumps(provenance, ensure_ascii=False, indent=2) + "\n",
                                               encoding="utf-8")
        if upstream is not None:
            from .project import _chdir
            from .report import render_report
            with _chdir(out.parent):  # relative path: no local directories in the report
                render_report(Path(out.name), timestamp=created if reproducible else None)
        refresh(out)
        # 随包带上重跑所需的输入，并记录可直接执行的命令（repro/run.sh 在包根目录执行）
        inputs_dir = out / "0.SupFile" / "inputs"
        inputs_dir.mkdir(parents=True, exist_ok=True)
        counts_name = f"counts{matrix.suffix.lower() or '.tsv'}"
        shutil.copy2(matrix, inputs_dir / counts_name)
        shutil.copy2(sheet_path, inputs_dir / "samplesheet.csv")
        command = ["python", "-m", "omicsflow", "deliver",
                   "--matrix", f"0.SupFile/inputs/{counts_name}",
                   "--metadata", "0.SupFile/inputs/samplesheet.csv",
                   "--group-column", design.group_column, "--organism", organism,
                   "--alpha", str(alpha), "--palette", palette,
                   "--name", name, "--out", f"../{out.name}_rerun"]
        for flag, value in (("--reference", reference), ("--target", target)):
            if value:
                command += [flag, value]
        if contrasts:
            shutil.copy2(contrasts, inputs_dir / "contrasts.yaml")
            command += ["--contrasts", "0.SupFile/inputs/contrasts.yaml"]
        if daily_sets:
            command += ["--gene-sets", ",".join(daily_sets)]
        if gmt is not None:
            shutil.copy2(gmt, inputs_dir / gmt.name)
            command += ["--gmt", f"0.SupFile/inputs/{gmt.name}"]
        manifest_path = out / "delivery.json"
        meta = json.loads(manifest_path.read_text(encoding="utf-8"))
        meta["repro_command"] = shlex.join(command)
        manifest_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        # 交付契约收尾：各层 README、TSV→XLSX、METHODS、QC_SUMMARY、repro 与 MD5.txt
        finalize_package(out, "rnaseq")
        summary = {
            "out": str(out),
            "levels": {level: len(list((out / level).rglob("*"))) if (out / level).is_dir() else 0 for level in LEVEL_NAMES},
            "files": sum(1 for p in out.rglob("*") if p.is_file()),
            "seconds": round(time.time() - started, 2),
            "pipeline_seconds": pipeline_seconds,
            "provenance": provenance,
            "manifest": manifest,
        }
        return summary
    finally:
        if not keep_work and tmp_root.exists():
            shutil.rmtree(tmp_root, ignore_errors=True)
