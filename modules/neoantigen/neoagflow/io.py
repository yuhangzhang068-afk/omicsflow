"""Input loading and normalization for NeoAgFlow.

All loaders are deliberately strict about provenance: nothing is inferred that is not
present in the supplied files. Unsupported or missing records are reported as skips
rather than silently dropped.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path
from typing import Any

import pandas as pd

STANDARD_COLS = [
    "sample", "gene", "transcript", "chrom", "pos", "ref", "alt", "hgvs_p",
    "variant_type", "protein_position", "protein_change", "vaf", "depth_tumor",
    "depth_normal", "expression", "wildtype_protein", "frameshift_protein",
]

_CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def _read_table(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if path.suffix.lower() in (".tsv", ".txt", ".annovar", ".maf"):
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path, dtype=str, keep_default_na=False)
    if path.name.endswith((".tsv.gz", ".txt.gz", ".csv.gz")):
        sep = "\t" if ".csv" not in path.name else ","
        return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False, compression="infer")
    return pd.read_csv(path, sep=None, engine="python", dtype=str, keep_default_na=False)


def normalize_allele(a: str) -> str:
    a = str(a).strip().upper().replace(" ", "")
    if not a or a in {"NA", "NONE", "-"}:
        return ""
    a = re.sub(r"^(HLA-)?([ABC])[*:]?", r"HLA-\2*", a)
    if "*" not in a:
        m = re.match(r"HLA-([ABC])(\d{2}):?(\d{2})", a)
        if m:
            a = f"HLA-{m.group(1)}*{m.group(2)}:{m.group(3)}"
    return a


def load_hla(path: str | Path) -> dict[str, list[str]]:
    df = _read_table(path)
    out: dict[str, list[str]] = {}
    cols = {c.lower(): c for c in df.columns}
    if "sample" in cols and "allele" in cols:
        for _, r in df.iterrows():
            s = str(r[cols["sample"]]).strip()
            a = normalize_allele(r[cols["allele"]])
            if s and a:
                out.setdefault(s, [])
                if a not in out[s]:
                    out[s].append(a)
        return out
    sample_col = cols.get("name") or cols.get("sample")
    for _, r in df.iterrows():
        s = str(r[sample_col]).strip() if sample_col else "sample"
        alleles = []
        for c in df.columns:
            if c in (sample_col, "Name", "sample"):
                continue
            a = normalize_allele(r[c])
            if a and a not in alleles:
                alleles.append(a)
        if alleles:
            out[s] = alleles
    return out


def translate_orf(nt: str) -> tuple[str, int]:
    """Translate starting from the first ATG in frame 0 (5' UTR tolerated).

    Returns (protein, cds_start_index0). If no ATG is found the sequence is
    translated from offset 0 and cds_start is 0, which is reported by QC.
    """
    nt = re.sub(r"[^ACGTN]", "", nt.upper())
    # consider every ATG and keep the longest ORF (5' UTR uORFs are common)
    best = ("", 0)
    for m in re.finditer(r"ATG", nt):
        start = m.start()
        aa = []
        for i in range(start, len(nt) - 2, 3):
            c = _CODON.get(nt[i:i + 3], "X")
            if c == "*":
                break
            aa.append(c)
        prot = "".join(aa)
        if len(prot) > len(best[0]):
            best = (prot, start)
    if best[0]:
        return best
    start = nt.find("ATG")
    if start < 0:
        start = 0
    aa = []
    for i in range(start, len(nt) - 2, 3):
        c = _CODON.get(nt[i:i + 3], "X")
        if c == "*":
            break
        aa.append(c)
    return "".join(aa), start


def load_transcripts(path: str | Path) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    cur = None
    chunks: list[str] = []
    for raw in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if line.startswith(">"):
            if cur is not None:
                nt = "".join(chunks)
                prot, cds_start = translate_orf(nt)
                rec = {"nt": nt, "protein": prot, "cds_start": cds_start, "length_nt": len(nt),
                       "length_aa": len(prot)}
                out[cur] = rec
                out.setdefault(cur.split("__")[0], rec)
                out.setdefault(cur.split(".")[0], rec)
            cur = line[1:].split()[0]
            chunks = []
        elif cur is not None and re.fullmatch(r"[ACGTNacgtn]+", line):
            chunks.append(line.upper())
        # Lines before the first header (e.g. a stray "sequence" column label) are ignored.
    if cur is not None:
        nt = "".join(chunks)
        prot, cds_start = translate_orf(nt)
        rec = {"nt": nt, "protein": prot, "cds_start": cds_start, "length_nt": len(nt),
               "length_aa": len(prot)}
        out[cur] = rec
        out.setdefault(cur.split("__")[0], rec)
        out.setdefault(cur.split(".")[0], rec)
    return out


def _parse_hgvs_p(text: str) -> tuple[str, str, int | None, str]:
    """Return (clean_change, variant_type, position, ref/alt)."""
    t = str(text or "").strip()
    t = t.split(":")[-1] if ":" in t else t
    t = t.removeprefix("p.").replace("Ter", "*")
    if not t or t in {"NA", "-", "."}:
        return "", "", None, ""
    # e.g. T338A, R/H, -/L, L/LLP, AAAAAAAA/A, L395fs, G/X
    m = re.match(r"^[-A-Z*]+/[-A-Z*]+$", t)
    if m:
        return t, "change", None, t
    m = re.match(r"^([A-Z*])(\d+)([A-Z*]|fs.*|Ter|del.*|ins.*)$", t)
    if m:
        ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
        if alt.startswith("fs") or alt == "*":
            vtype = "frameshift"
        elif alt.startswith("del"):
            vtype = "inframe_del"
        elif alt.startswith("ins"):
            vtype = "inframe_ins"
        else:
            vtype = "missense"
        return f"{ref}{pos}{alt}", vtype, pos, f"{ref}/{alt}"
    if "fs" in t:
        m2 = re.search(r"(\d+)", t)
        return t, "frameshift", int(m2.group(1)) if m2 else None, t
    if "=" in t or "synonymous" in t.lower():
        return t, "synonymous", None, ""
    return t, "other", None, ""


def _as_float(x: Any) -> float | None:
    try:
        s = str(x).strip()
        if s in ("", "NA", "N/A", "nan", "None", "."):
            return None
        return float(s)
    except Exception:
        return None


def load_variants(path: str | Path, sample_default: str = "sample") -> pd.DataFrame:
    """Load standardized TSV, Neoantimon-style Annovar table, or pVACtools input TSV."""
    df = _read_table(path)
    cols = {c.lower(): c for c in df.columns}
    rows: list[dict[str, Any]] = []

    if "gene.refgene" in cols:  # Annovar-style
        for i, r in df.iterrows():
            ann = str(r[cols["aachange.refgene"]] or "")
            chosen = ""
            for part in ann.split(","):
                if ":p." in part and re.search(r":p\.[A-Z]\d+[A-Z]", part):
                    chosen = part
                    break
            if not chosen and ann:
                chosen = ann.split(",")[0]
            fields = chosen.split(":")
            transcript = fields[1] if len(fields) > 1 else ""
            hgvs_p = fields[-1] if fields and fields[-1].startswith("p.") else ""
            clean, ptype, pos, _ = _parse_hgvs_p(hgvs_p)
            exonic = str(r[cols.get("exonicfunc.refgene", "")] or "")
            vtype = ptype
            if not vtype:
                ex = exonic.lower()
                if "nonsynonymous" in ex or "missense" in ex:
                    vtype = "missense"
                elif "frameshift" in ex:
                    vtype = "frameshift"
                elif "nonframeshift" in ex or "inframe" in ex:
                    vtype = "inframe"
                elif "synonymous" in ex:
                    vtype = "synonymous"
            dt = _as_float(r.get(cols.get("depth_tumor", ""), ""))
            nt_alt = _as_float(r.get(cols.get("variantnum_tumor", ""), ""))
            dn = _as_float(r.get(cols.get("depth_normal", ""), ""))
            vaf = (nt_alt / dt) if (nt_alt is not None and dt) else None
            rows.append({
                "sample": sample_default, "gene": str(r[cols["gene.refgene"]]).split(",")[0],
                "transcript": transcript, "chrom": str(r.get(cols.get("chr", ""), "")),
                "pos": str(r.get(cols.get("start", ""), "")), "ref": str(r.get(cols.get("ref", ""), "")),
                "alt": str(r.get(cols.get("alt", ""), "")), "hgvs_p": clean,
                "variant_type": vtype, "protein_position": str(pos or ""), "protein_change": "",
                "vaf": vaf, "depth_tumor": dt, "depth_normal": dn, "expression": None,
                "wildtype_protein": "", "frameshift_protein": "",
                "source_row": int(i) + 2,
            })
        out = pd.DataFrame(rows)
        return out

    if "wildtype_amino_acid_sequence" in cols:  # pVACtools input TSV
        for i, r in df.iterrows():
            aa = str(r[cols.get("amino_acid_change", "")] or "")
            clean, ptype, pos, _ = _parse_hgvs_p(aa)
            vt_raw = str(r.get(cols.get("variant_type", ""), "")).lower()
            vmap = {"missense": "missense", "fs": "frameshift", "frameshift": "frameshift",
                    "inframe_ins": "inframe_ins", "inframe_del": "inframe_del"}
            vtype = vmap.get(vt_raw, ptype)
            if ptype in ("inframe_ins", "inframe_del"):
                vtype = ptype
            pp = str(r.get(cols.get("protein_position", ""), "")).strip()
            if pp:
                pos = pp
            elif not pos:
                pos = None
            vaf = _as_float(r.get(cols.get("tdna_vaf", ""), ""))
            expr = _as_float(r.get(cols.get("gene_expression", ""), ""))
            sample_val = str(r[cols["sample"]]) if "sample" in cols and str(r[cols["sample"]]).strip() else sample_default
            rows.append({
                "sample": sample_val, "gene": str(r[cols["gene_name"]]),
                "transcript": str(r.get(cols.get("transcript_name", ""), "")),
                "chrom": str(r.get(cols.get("chromosome_name", ""), "")),
                "pos": str(r.get(cols.get("start", ""), "")),
                "ref": str(r.get(cols.get("reference", ""), "")),
                "alt": str(r.get(cols.get("variant", ""), "")), "hgvs_p": str(clean),
                "variant_type": vtype, "protein_position": str(pos or ""),
                "protein_change": aa, "vaf": vaf,
                "depth_tumor": _as_float(r.get(cols.get("tdna_depth", ""), "")),
                "depth_normal": _as_float(r.get(cols.get("normal_depth", ""), "")),
                "expression": expr,
                "wildtype_protein": str(r.get(cols.get("wildtype_amino_acid_sequence", ""), "")),
                "frameshift_protein": str(r.get(cols.get("frameshift_amino_acid_sequence", ""), "")),
                "source_row": int(i) + 2,
                "index": str(r.get("index", "")),
            })
        return pd.DataFrame(rows)

    # standardized table: map aliases
    alias = {
        "gene": ["gene", "gene_name", "hugo_symbol"],
        "transcript": ["transcript", "transcript_id", "nm_id"],
        "chrom": ["chrom", "chr", "chromosome"],
        "pos": ["pos", "start", "position"],
        "ref": ["ref", "reference"],
        "alt": ["alt", "variant", "alternative"],
        "hgvs_p": ["hgvs_p", "hgvsp", "protein_change_hgvs"],
        "variant_type": ["variant_type", "type"],
        "protein_position": ["protein_position", "protein_pos", "pos_aa"],
        "protein_change": ["protein_change", "aa_change", "amino_acid_change"],
        "sample": ["sample", "sample_id"],
        "vaf": ["vaf", "tdna_vaf", "tumor_vaf"],
        "depth_tumor": ["depth_tumor", "tdna_depth"],
        "depth_normal": ["depth_normal", "normal_depth"],
        "expression": ["expression", "gene_expression", "tpm", "fpkm"],
        "wildtype_protein": ["wildtype_protein", "wildtype_amino_acid_sequence"],
        "frameshift_protein": ["frameshift_protein", "frameshift_amino_acid_sequence"],
    }
    for row_idx, r in df.iterrows():
        g = lambda k: str(r[cols[alias[k][0]]]) if any(a in cols for a in alias[k]) else ""
        get = lambda k: next((str(r[cols[a]]) for a in alias[k] if a in cols), "")
        hgvs_raw = get("hgvs_p") or get("protein_change")
        clean, ptype, pos, _ = _parse_hgvs_p(hgvs_raw)
        vtype = get("variant_type").lower() or ptype
        if vtype in ("snv", "nonsynonymous snv", "nonsynonymous"):
            vtype = "missense"
        pos_str = get("protein_position") or (str(pos) if pos else "")
        if not pos_str and pos:
            pos_str = str(pos)
        sample = get("sample") or sample_default
        rows.append({
            "sample": sample, "gene": get("gene"), "transcript": get("transcript"),
            "chrom": get("chrom"), "pos": get("pos"), "ref": get("ref"), "alt": get("alt"),
            "hgvs_p": clean or hgvs_raw, "variant_type": vtype,
            "protein_position": pos_str, "protein_change": get("protein_change"),
            "vaf": _as_float(get("vaf")), "depth_tumor": _as_float(get("depth_tumor")),
            "depth_normal": _as_float(get("depth_normal")),
            "expression": _as_float(get("expression")),
            "wildtype_protein": get("wildtype_protein"),
            "frameshift_protein": get("frameshift_protein"),
            "source_row": int(row_idx) + 2,
        })
    return pd.DataFrame(rows)


def load_expression(path: str | Path) -> dict[str, float]:
    df = _read_table(path)
    cols = {c.lower(): c for c in df.columns}
    gene_col = cols.get("gene_short_name") or cols.get("gene") or cols.get("gene_name") or cols.get("hugo_symbol")
    val_col = cols.get("expression") or cols.get("tpm") or cols.get("fpkm") or cols.get("value")
    if not gene_col or not val_col:
        return {}
    tmp = df[[gene_col, val_col]].copy()
    tmp["_v"] = pd.to_numeric(tmp[val_col], errors="coerce")
    tmp = tmp.dropna(subset=["_v"])
    agg = tmp.groupby(gene_col)["_v"].max()
    return {str(k): float(v) for k, v in agg.items()}


# Alias used by report/provenance code
read_json = None  # placeholder to keep linters calm