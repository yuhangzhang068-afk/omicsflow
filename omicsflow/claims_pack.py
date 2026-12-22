"""crosscheck artifact pack for one delivery package.

The pack is written from the same context dict that renders ``report.html``
(:func:`omicsflow.report.build_context`) and from the differential table that context was built
from, so every sentence, every ``expected`` and every ``value`` comes from one variable: nothing
is typed in by hand. Change a number in the data and the sentence, the data claim and the text
claim all move together.

Layout (crosscheck/0.1, ``docs/PROTOCOL.md`` §3)::

    0.SupFile/crosscheck_pack/
        report.md        one sentence per line, numbers only, no causal wording
        claims.json      two claims per sentence: one against the data, one against the text
        manifest.json    sha256 of report.md and the two data files
        data/samples.csv       sample,group
        data/differential.csv  the eight standard columns + significant (yes / no)

Only the first contrast of a package is covered; the sentence pack is a numeric summary of the
report, not a copy of it.
"""

from __future__ import annotations
from .errors import OmicsFlowError, Severity

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

from .report import build_context

CLAIMS_SCHEMA = "crosscheck.claims/0.1"
MANIFEST_SCHEMA = "crosscheck.manifest/0.1"
STANDARD_COLUMNS = ("gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
TOP_N = 5
SAMPLES_CSV = "data/samples.csv"
DIFFERENTIAL_CSV = "data/differential.csv"
HEADER_LINES = 3  # title, blank line, one-line provenance note


class ClaimsPackError(OmicsFlowError, RuntimeError):
    """Raised when the package does not contain what a claims pack needs."""

    code = "E_CLAIMS_PACK"
    severity = Severity.NEEDS_HUMAN
    hint = "检查交付包里的差异表/富集表是否完整"


def _write_csv(path: Path, header: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _read_tsv(path: Path) -> tuple[list[str], list[dict]]:
    """Read a TSV keeping every cell as the exact text that is in the file."""
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), [dict(row) for row in reader]


def _is_significant(padj_text: str | None, alpha) -> bool:
    """Same rule as the engine: ``padj < alpha`` with missing padj counted as not significant."""
    text = (padj_text or "").strip()
    if not text:
        return False
    try:
        return float(text) < float(alpha)
    except ValueError:
        return False


class _Book:
    """Collects ``report.md`` lines and the claims that point at them."""

    def __init__(self) -> None:
        self.lines: list[str] = []
        self.claims: list[dict] = []

    def line(self, text: str) -> int:
        self.lines.append(text)
        return len(self.lines)

    def claim(self, kind: str, ctype: str, text: str, line: int, params: dict,
              direction: str | None = None, *, unit: str = "", comparison: dict | None = None,
              statistic: str = "value", design: str = "observational",
              display: dict | None = None) -> str:
        cid = f"C{len(self.claims) + 1:03d}"
        item = {"id": cid, "kind": kind, "type": ctype, "text": text,
                "locator": f"report.md#L{line}", "params": params,
                "comparison": comparison, "unit": unit, "asserts_direction": direction,
                "statistic": statistic, "design": design}
        if display is not None:
            item["display"] = display
        self.claims.append(item)
        return cid

    def sentence(self, sentence: str, data: dict, quote: str, value, *,
                 unit: str = "", comparison: dict | None = None,
                 statistic: str = "value", text_statistic: str | None = None,
                 design: str = "observational", display: dict | None = None) -> None:
        """One sentence, two claims: one against the data, one against the text.

        ``text_statistic`` lets a ``csv_shape`` data claim pair with a ``count`` text claim,
        because crosscheck requires the statistic dimension to be compatible with the primitive.
        """
        line = self.line(sentence)
        self.claim(data["kind"], data["type"], data["text"], line, data["params"],
                   data.get("direction"), unit=unit, comparison=comparison,
                   statistic=statistic, design=design, display=display)
        self.claim("text_number", "numeric", sentence, line,
                   {"file": "report.md", "quote": quote, "value": value, "tol": 0},
                   direction=data.get("direction"), unit=unit, comparison=comparison,
                   statistic=text_statistic or statistic, design=design, display=display)


def build_pack(package: str | Path, out_dir: str | Path | None = None) -> dict:
    """Write the crosscheck pack of ``package`` and return a small summary."""
    package = Path(package)
    context = build_context(package)  # the very dict report.html is rendered from
    design = context.get("design")
    contrasts = context.get("contrasts") or []
    if not design or not contrasts:
        raise ClaimsPackError("交付包里没有 design.yaml 或差异结果，无法生成核对包")

    pack = Path(out_dir) if out_dir else package / "0.SupFile" / "crosscheck_pack"
    (pack / "data").mkdir(parents=True, exist_ok=True)

    # ---- data/samples.csv -------------------------------------------
    id_col, group_col = design["sample_id_column"], design["group_column"]
    samples = [[str(row.get(id_col, "")), str(row.get(group_col, ""))] for row in context["samples"]]
    samples_header = ["sample", "group"]
    _write_csv(pack / SAMPLES_CSV, samples_header, samples)

    # ---- data/differential.csv --------------------------------------
    contrast = contrasts[0]
    alpha = context["engine"]["alpha"]
    header, rows = _read_tsv(package / contrast["table"])
    missing = [column for column in STANDARD_COLUMNS if column not in header]
    if missing:
        raise ClaimsPackError(f"差异结果表缺少标准列：{', '.join(missing)}")
    diff_header = list(STANDARD_COLUMNS) + ["significant"]
    diff_rows = [[row.get(column, "") for column in STANDARD_COLUMNS]
                 + ["yes" if _is_significant(row.get("padj"), alpha) else "no"] for row in rows]
    _write_csv(pack / DIFFERENTIAL_CSV, diff_header, diff_rows)
    by_id = {row["gene_id"]: row for row in rows}
    # How often each gene ID occurs; a csv_cell claim needs exactly one matching row. Counted in
    # one pass: a nested scan is quadratic and took ~55 s on a 52k-gene table (O19 scale run).
    id_counts = Counter(row["gene_id"] for row in rows)

    book = _Book()
    book.line(f"# {context['project']} · 数值核对包（crosscheck/0.1）")
    book.line("")
    intro = book.line(
        f"本包由 OmicsFlow {context['omicsflow_version']} 从交付包 {context['package_name']} 自动生成，"
        f"覆盖对比 {contrast['id']}（{contrast['target']} vs {contrast['reference']}）。")
    for relative in (SAMPLES_CSV, DIFFERENTIAL_CSV):
        book.claim("file_hash", "hash", f"{relative} 的 sha256 与清单一致", intro,
                   {"file": relative, "sha256": _sha256(pack / relative)},
                   unit="", comparison=None, statistic="hash", design="observational")

    n_samples = int(context["n_samples"])
    book.sentence(
        f"共 {n_samples} 个样本。",
        {"kind": "sample_n", "type": "count", "text": f"样本表共 {n_samples} 行",
         "params": {"file": SAMPLES_CSV, "expected": n_samples}},
        f"共 {n_samples} 个样本", n_samples, unit="个", statistic="count")

    for level in design["levels"]:
        count = sum(1 for _, group in samples if group == str(level))
        book.sentence(
            f"{level} 组 {count} 个样本。",
            {"kind": "sample_n", "type": "count", "text": f"{level} 组样本数为 {count}",
             "params": {"file": SAMPLES_CSV, "where": {"group": str(level)}, "expected": count}},
            f"{level} 组 {count} 个样本", count, unit="个", statistic="count")

    book.sentence(
        f"样本表共 {len(samples)} 行、{len(samples_header)} 列。",
        {"kind": "csv_shape", "type": "count",
         "text": f"样本表为 {len(samples)} 行 {len(samples_header)} 列",
         "params": {"file": SAMPLES_CSV, "rows": len(samples), "cols": len(samples_header)}},
        f"样本表共 {len(samples)} 行", len(samples), unit="", statistic="shape",
        text_statistic="count")

    n_rows = int(contrast["n_rows"])
    book.sentence(
        f"差异结果表共 {n_rows} 行、{len(diff_header)} 列。",
        {"kind": "csv_shape", "type": "count",
         "text": f"差异结果表为 {n_rows} 行 {len(diff_header)} 列",
         "params": {"file": DIFFERENTIAL_CSV, "rows": n_rows, "cols": len(diff_header)}},
        f"差异结果表共 {n_rows} 行", n_rows, unit="", statistic="shape",
        text_statistic="count")

    n_significant = int(contrast["n_significant"])
    book.sentence(
        f"显著基因 {n_significant} 个（padj < {alpha}）。",
        {"kind": "sample_n", "type": "count", "text": f"显著基因数为 {n_significant}",
         "params": {"file": DIFFERENTIAL_CSV, "where": {"significant": "yes"}, "expected": n_significant}},
        f"显著基因 {n_significant} 个", n_significant, unit="个", statistic="count")

    for gene in contrast["top_genes"][:TOP_N]:
        gene_id, name = str(gene["gene_id"]), str(gene["gene_name"])
        shown = str(gene["log2FoldChange"])
        raw = by_id.get(gene_id, {}).get("log2FoldChange", "")
        if id_counts.get(gene_id, 0) != 1:
            continue  # csv_cell needs exactly one matching row
        try:
            expected, value = float(raw), float(shown)
        except ValueError:
            continue  # nothing numeric to claim
        direction = "up" if expected > 0 else "down" if expected < 0 else None
        decimals = len(shown.split(".", 1)[1]) if "." in shown else 0
        book.sentence(
            f"基因 {name}（{gene_id}）的 log2FoldChange 为 {shown}。",
            {"kind": "csv_cell", "type": "numeric",
             "text": f"{name}（{gene_id}）的 log2FoldChange 为 {shown}",
             "params": {"file": DIFFERENTIAL_CSV, "where": {"gene_id": gene_id},
                        "column": "log2FoldChange", "expected": expected, "tol": 0},
             "direction": direction},
            f"log2FoldChange 为 {shown}", value, unit="",
            comparison={"column": "group", "numerator": str(contrast["target"]),
                        "reference": str(contrast["reference"])},
            statistic="log2_fold_change", design="observational",
            display={"as": "proportion", "decimals": decimals})

    (pack / "report.md").write_text("\n".join(book.lines) + "\n", encoding="utf-8")
    (pack / "claims.json").write_text(
        json.dumps({"schema": CLAIMS_SCHEMA, "claims": book.claims}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    files = ["report.md", SAMPLES_CSV, DIFFERENTIAL_CSV]
    manifest = {"schema": MANIFEST_SCHEMA, "files": {name: _sha256(pack / name) for name in files}}
    (pack / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                                        encoding="utf-8")
    return {"pack": str(pack), "contrast": contrast["id"], "claims": len(book.claims),
            "sentences": len(book.lines) - HEADER_LINES, "files": files}
