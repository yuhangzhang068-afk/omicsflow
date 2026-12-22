"""Variant-to-peptide engine.

Generates mutant and matched wild-type peptides for missense, in-frame indel and
frameshift variants. Generation rules are deterministic and mirrored in
``tests/test_peptides.py``.
"""
from __future__ import annotations

import difflib
import re
from typing import Any

AA = set("ACDEFGHIKLMNPQRSTVWY")


def _parse_change(change: str) -> tuple[str, str]:
    c = str(change or "").strip().replace("p.", "")
    if "/" in c:
        a, b = c.split("/", 1)
        return a, b
    m = re.match(r"^([A-Z*])\d+([A-Z*].*)$", c)
    if m:
        return m.group(1), m.group(2)
    return "", ""


def _pos_range(pos: Any) -> tuple[int, int]:
    s = str(pos).strip()
    m = re.match(r"(\d+)(?:\s*[-–]\s*(\d+))?", s)
    if not m:
        raise ValueError(f"invalid protein position: {pos!r}")
    a = int(m.group(1))
    b = int(m.group(2)) if m.group(2) else a
    return a, b


def apply_variant(wt: str, vtype: str, change: str, pos: Any,
                  frameshift: str = "") -> dict[str, Any]:
    """Apply a protein-level variant and return mutant sequence + edit metadata."""
    wt = str(wt or "").upper().replace("*", "")
    if not wt:
        raise ValueError("empty wild-type protein sequence")
    vtype = (vtype or "").lower()
    if vtype in ("frameshift", "fs"):
        if not frameshift:
            raise ValueError("frameshift variant lacks frameshift_amino_acid_sequence")
        fs = str(frameshift).upper().replace("*", "")
        p, _ = _pos_range(pos)
        return {"mutant": fs, "wt": wt, "edit_start": max(0, p - 1), "edit_end": len(fs),
                "mode": "frameshift", "breakpoint": p}
    if vtype in ("inframe_ins", "inframe_del", "inframe", "missense", ""):
        ref, alt = _parse_change(change)
        if not ref and vtype == "missense":
            raise ValueError(f"cannot parse protein change: {change!r}")
        if alt in ("-", "NA"):
            alt = ""
        if alt in ("*", "X") or "fs" in alt:
            raise ValueError("termination or frameshift change requires a frameshift sequence")
        start, end = _pos_range(pos) if str(pos).strip() else (0, 0)
        if ref == "-" or vtype == "inframe_ins" and ref in ("", "-"):
            idx = start  # insertion after residue `start` (1-based)
            mut = wt[:idx] + alt + wt[idx:]
            return {"mutant": mut, "wt": wt, "edit_start": idx, "edit_end": idx + len(alt),
                    "mode": "inframe_ins", "breakpoint": start}
        if vtype in ("inframe_ins", "inframe_del"):
            s0 = max(0, start - 1)
            e0 = max(s0, end)
            mut = wt[:s0] + alt + wt[e0:]
            return {"mutant": mut, "wt": wt, "edit_start": s0, "edit_end": s0 + len(alt),
                    "mode": vtype, "breakpoint": start}
        # missense / single-residue replacement
        if start <= 0:
            raise ValueError("missing protein_position")
        i = start - 1
        if i >= len(wt):
            raise ValueError(f"protein_position {start} exceeds sequence length {len(wt)}")
        if ref and ref not in (wt[i], "-", "X"):
            raise ValueError(f"reference mismatch at {start}: expected {wt[i]}, got {ref}")
        mut = wt[:i] + alt + wt[i + 1:]
        return {"mutant": mut, "wt": wt, "edit_start": i, "edit_end": i + len(alt),
                "mode": "missense", "breakpoint": start}
    raise ValueError(f"unsupported variant type: {vtype}")


def generate_peptides(wt: str, vtype: str, change: str, pos: Any,
                      lengths: tuple[int, ...] = (8, 9, 10, 11),
                      frameshift: str = "", max_fs_flank: int = 40) -> list[dict[str, Any]]:
    """Generate mutation-spanning novel peptides and matched WT peptides."""
    res = apply_variant(wt, vtype, change, pos, frameshift=frameshift)
    mut, ref, mode = res["mutant"], res["wt"], res["mode"]
    start, end, bp = res["edit_start"], res["edit_end"], res["breakpoint"]
    out: list[dict[str, Any]] = []
    seen: set[tuple[str, str, int]] = set()
    for k in lengths:
        if len(mut) < k:
            continue
        if mode == "missense":
            # windows containing the mutated position
            for s in range(max(0, start - k + 1), min(start, len(mut) - k) + 1):
                pep = mut[s:s + k]
                wpep = ref[s:s + k] if len(ref) >= s + k else ""
                if pep == wpep or not set(pep).issubset(AA):
                    continue
                key = (pep, wpep, len(pep))
                if key in seen:
                    continue
                seen.add(key)
                out.append({"peptide": pep, "wt_peptide": wpep, "length": len(pep),
                            "mut_pos_in_peptide": start - s + 1,
                            "mode": mode, "novel": True})
        elif mode in ("inframe_ins", "inframe_del"):
            if vtype in ("inframe_del",):
                starts = range(max(0, start - k + 1), min(start, len(mut) - k) + 1)
            else:
                starts = range(max(0, start - k + 1), min(start + max(1, end - start), len(mut) - k) + 1)
            for s in starts:
                pep = mut[s:s + k]
                if not set(pep).issubset(AA):
                    continue
                # paired WT window anchored at the same relative offset from the edit start
                ws = s
                wpep = ref[ws:ws + k] if len(ref) >= ws + k else ""
                if wpep == pep:
                    wpep = ""
                if pep in ref and vtype != "inframe_del":
                    continue
                key = (pep, wpep, len(pep))
                if key in seen:
                    continue
                seen.add(key)
                out.append({"peptide": pep, "wt_peptide": wpep, "length": len(pep),
                            "mut_pos_in_peptide": max(1, min(k, bp - s)),
                            "mode": mode, "novel": True})
        else:  # frameshift: novel windows around the neo-ORF breakpoint
            lo = max(0, start - k + 1)
            hi = min(len(mut) - k, start + max_fs_flank, len(mut) - k)
            for s in range(lo, hi + 1):
                pep = mut[s:s + k]
                if pep in ref or not set(pep).issubset(AA):
                    continue
                key = (pep, "", len(pep))
                if key in seen:
                    continue
                seen.add(key)
                out.append({"peptide": pep, "wt_peptide": "", "length": len(pep),
                            "mut_pos_in_peptide": max(1, min(k, bp - s)),
                            "mode": mode, "novel": True})
    return out


def peptide_properties(pep: str) -> dict[str, float]:
    """Transparent sequence descriptors used for manufacturability scoring."""
    pep = pep.upper()
    n = max(1, len(pep))
    hydro = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
             "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
             "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
    gravy = sum(hydro.get(a, 0.0) for a in pep) / n
    charge = sum(1 for a in pep if a in "KR") - sum(1 for a in pep if a in "DE")
    aromatic = sum(1 for a in pep if a in "FWY") / n
    cys = pep.count("C")
    return {"gravy": round(gravy, 4), "net_charge": round(float(charge), 2),
            "aromatic_fraction": round(aromatic, 4), "cysteine_count": int(cys)}