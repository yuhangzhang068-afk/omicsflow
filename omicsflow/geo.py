"""GEO phenotype acquisition for the one-click public-dataset entry point.

Only public GEO FTP endpoints are used (no account, no API key):
``https://ftp.ncbi.nlm.nih.gov/geo/series/GSE<prefix>nnn/<GSE>/matrix/<GSE>_series_matrix.txt.gz``

The parser understands the small subset of SOFT series-matrix fields needed to build a
sample sheet and a design suggestion: series title/summary/platform, sample accession/title/
source/organism/library strategy and all ``!Sample_characteristics_ch1`` key/value pairs.
Expression values are intentionally not extracted here; the one-click entry point takes a
count matrix separately so that raw counts and phenotype metadata have a clear provenance.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import re
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series"
DESIGN_HINTS = ("group", "treatment", "condition", "disease", "genotype", "status",
                "diagnosis", "response", "stage", "sex", "age", "time", "batch")
STRONG_GROUP_HINTS = ("group", "treatment", "condition", "disease", "genotype", "status",
                      "diagnosis", "response")


@dataclass
class SeriesMatrix:
    series: dict = field(default_factory=dict)
    samples: list[dict] = field(default_factory=list)
    characteristics: list[dict] = field(default_factory=list)


def _geo_prefix(accession: str) -> str:
    m = re.fullmatch(r"GSE(\d+)", accession.strip().upper())
    if not m:
        raise ValueError("GEO 系列号应形如 GSE12345")
    digits = m.group(1)
    if len(digits) <= 3:
        return f"GSEnnn"
    return f"GSE{digits[:-3]}nnn"


def series_matrix_url(accession: str) -> str:
    acc = accession.strip().upper()
    return f"{GEO_FTP}/{_geo_prefix(acc)}/{acc}/matrix/{acc}_series_matrix.txt.gz"


def _split_characteristic(item: str) -> tuple[str, str]:
    text = item.strip()
    if ":" in text:
        key, value = text.split(":", 1)
        key = re.sub(r"[^0-9A-Za-z_]+", "_", key.strip().strip('"')).strip("_").lower()
        if key and len(key) <= 40:
            return key, value.strip()
    return "characteristics", text


def parse_series_matrix(text: str) -> SeriesMatrix:
    """Parse SOFT series-matrix text into series metadata, samples and characteristics."""
    result = SeriesMatrix()
    fields: dict[str, list[str]] = {}
    for raw in text.splitlines():
        if raw.startswith("!Series_"):
            key, _, value = raw.partition("\t")
            result.series[key[len("!Series_"):].lower()] = value.strip().strip('"')
        elif raw.startswith("!Sample_"):
            key, _, value = raw.partition("\t")
            name = key[len("!Sample_"):].lower()
            cells = [c.strip().strip('"') for c in value.split("\t")]
            fields.setdefault(name, []).append(cells)
    # sample blocks: columns of each first three rows
    geo_acc = (fields.get("geo_accession") or [[]])[0]
    titles = (fields.get("title") or [[]])[0]
    source = (fields.get("source_name_ch1") or [[]])[0]
    organisms = (fields.get("organism_ch1") or [[]])[0]
    strategy = (fields.get("library_strategy") or [[]])[0]
    n = len(geo_acc)
    if n == 0:
        return result
    chars_rows = fields.get("characteristics_ch1") or []
    per_sample_chars: list[dict[str, str]] = [{} for _ in range(n)]
    for row in chars_rows:
        for i in range(min(n, len(row))):
            key, value = _split_characteristic(row[i])
            if not value:
                continue
            base = key
            k = base
            j = 2
            while k in per_sample_chars[i]:
                k = f"{base}_{j}"
                j += 1
            per_sample_chars[i][k] = value

    def _cell(values: list[str], i: int) -> str:
        return values[i] if i < len(values) else ""

    for i in range(n):
        rec = {
            "sample": geo_acc[i],
            "geo_accession": geo_acc[i],
            "title": _cell(titles, i),
            "source_name": _cell(source, i),
            "organism": _cell(organisms, i),
            "library_strategy": _cell(strategy, i),
        }
        rec.update(per_sample_chars[i])
        result.samples.append(rec)
        result.characteristics.append(per_sample_chars[i])
    return result


def _download(url: str, timeout: int) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "omicsflow-geo/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def suggest_design(samples: list[dict]) -> list[dict]:
    """Suggest group-like metadata columns from GEO characteristics.

    A column qualifies when it has 2..10 distinct non-empty values, every value occurs at
    least twice, and it is not an identifier (all distinct). Priority is given to columns
    whose names look like grouping/treatment metadata; all qualifying candidates are returned
    sorted by priority then name so the caller can confirm.
    """
    if not samples:
        return []
    keys: list[str] = []
    for rec in samples:
        for key in rec:
            if key not in ("sample", "geo_accession", "title", "source_name", "organism", "library_strategy") and key not in keys:
                keys.append(key)
    out: list[dict] = []
    n = len(samples)
    for key in keys:
        values = [str(rec.get(key, "")).strip() for rec in samples]
        present = [v for v in values if v]
        if len(present) < n or len(present) < 4:
            continue
        distinct = sorted(set(present))
        if not (2 <= len(distinct) <= 10):
            continue
        counts = {v: present.count(v) for v in distinct}
        if any(c < 2 for c in counts.values()):
            continue
        low_key = key.lower()
        if any(h in low_key for h in STRONG_GROUP_HINTS):
            priority = 0
        elif any(h in low_key for h in DESIGN_HINTS):
            priority = 1
        else:
            priority = 2
        control_words = ("untreated", "control", "ctrl", "vehicle", "healthy", "normal",
                         "wild", "wt", "sham", "naive", "placebo", "baseline", "mock")
        case_words = ("dex", "treated", "treatment", "disease", "case", "tumor", "tumour",
                      "ko", "mutant", "patient", "infected", "drug")
        def _ref_rank(level: str) -> tuple[int, int]:
            low = level.lower()
            if any(word == low or word in low for word in control_words):
                return (0, len(low))
            return (1, 0)
        ordered = sorted(distinct, key=lambda v: (_ref_rank(v), v.lower()))
        recommended_reference = ordered[0]
        rest = [v for v in ordered if v != recommended_reference]
        rest.sort(key=lambda v: (0 if any(w in v.lower() for w in case_words) else 1,
                                 len(v), v.lower()))
        recommended_target = rest[0] if rest else recommended_reference
        contrasts = [{"variable": key, "reference": recommended_reference, "target": t}
                     for t in rest]
        out.append({
            "column": key,
            "levels": distinct,
            "counts": counts,
            "priority": priority,
            "recommended_reference": recommended_reference,
            "recommended_target": recommended_target,
            "suggested_contrasts": contrasts,
            "reason": ("名称像分组/处理列" if priority == 0 else "取值重复且类别数适中")
                      + f"（{len(distinct)} 个水平，每水平 ≥2 样本）",
        })
    out.sort(key=lambda item: (item["priority"], item["column"]))
    return out


def _write_samplesheet(samples: list[dict], path: Path) -> None:
    columns: list[str] = []
    for rec in samples:
        for key in rec:
            if key not in columns:
                columns.append(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        for rec in samples:
            writer.writerow({k: rec.get(k, "") for k in columns})


def fetch_geo_series(accession: str, out_dir: str | Path, *, timeout: int = 30,
                     fetcher=None, save_matrix: bool = True) -> dict:
    """Download a GEO series matrix, write ``samplesheet.csv`` + ``geo.json``.

    ``fetcher`` is injectable for offline tests: ``fetcher(url, timeout) -> bytes``.
    """
    acc = accession.strip().upper()
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    url = series_matrix_url(acc)
    raw = (fetcher or _download)(url, timeout)
    text = gzip.decompress(raw).decode("utf-8", errors="replace")
    parsed = parse_series_matrix(text)
    if not parsed.samples:
        raise ValueError(f"{acc} 的 series matrix 里没有样本信息：{url}")
    matrix_path = out / f"{acc}_series_matrix.txt.gz"
    if save_matrix:
        matrix_path.write_bytes(raw)
    sheet = out / "samplesheet.csv"
    _write_samplesheet(parsed.samples, sheet)
    suggestions = suggest_design(parsed.samples)
    metadata = {
        "accession": acc,
        "source_url": url,
        "series": parsed.series,
        "n_samples": len(parsed.samples),
        "characteristics_columns": sorted({k for rec in parsed.characteristics for k in rec}),
        "design_suggestions": suggestions,
        "samplesheet": sheet.name,
        "series_matrix_file": matrix_path.name if save_matrix else None,
        "samples": parsed.samples,
    }
    (out / "geo.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2) + "\n",
                                  encoding="utf-8")
    return metadata


def cmd_geo(args) -> int:
    action = getattr(args, "geo_command", None) or "fetch"
    if action != "fetch":
        print("用法：omicsflow geo fetch --gse GSE52778 --out .cache/geo/GSE52778")
        return 2
    try:
        info = fetch_geo_series(args.gse, args.out, timeout=getattr(args, "timeout", 30))
    except Exception as exc:  # noqa: BLE001 - CLI boundary
        print(f"[geo] 获取失败：{exc}")
        return 3
    print(f"[geo] {info['accession']}：{info['n_samples']} 个样本；表型列 "
          f"{', '.join(info['characteristics_columns']) or '（无）'}")
    print(f"      samplesheet：{Path(args.out) / info['samplesheet']}")
    if info["design_suggestions"]:
        top = info["design_suggestions"][0]
        print(f"      分组建议：{top['column']}（{', '.join(top['levels'])}；"
              f"参考 {top['recommended_reference']}，目标 {top['recommended_target']}）")
    else:
        print("      分组建议：未自动识别（请在 samplesheet 中确认分组列）")
    return 0
