#!/usr/bin/env python3
"""WCAG 2.1 contrast check for web/src/tokens.css (G5 evidence) -> docs/design/CONTRAST.json."""
import json, re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
css = (ROOT / "web/src/tokens.css").read_text(encoding="utf-8")

def parse(block: str) -> dict:
    return {m.group(1): m.group(2) for m in re.finditer(r"--([\w-]+):\s*(#[0-9a-fA-F]{6})", block)}

light_block = css.split(':root[data-theme="dark"]')[0]
dark_block = css.split(':root[data-theme="dark"]')[1]
themes = {"light": parse(light_block), "dark": parse(dark_block)}

def lum(hexv: str) -> float:
    r, g, b = [int(hexv[i:i+2], 16) / 255 for i in (1, 3, 5)]
    f = lambda c: c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4
    return 0.2126 * f(r) + 0.7152 * f(g) + 0.0722 * f(b)

def ratio(a: str, b: str) -> float:
    la, lb = lum(a), lum(b)
    hi, lo = max(la, lb), min(la, lb)
    return round((hi + 0.05) / (lo + 0.05), 2)

pairs = [("ink", "paper"), ("ink", "paper-2"), ("muted", "paper"), ("muted", "paper-2"), ("muted", "paper-3"),
         ("accent", "paper"), ("accent-ink", "paper"), ("accent-ink", "accent-soft"), ("green", "paper"),
         ("amber", "paper"), ("red", "paper"), ("paper-2", "ink"), ("paper-2", "accent")]
out = {"standard": "WCAG 2.1 AA normal text ≥ 4.5:1", "themes": {}}
all_ok = True
for tname, t in themes.items():
    rows = []
    for fg, bg in pairs:
        if fg not in t or bg not in t:
            continue
        r = ratio(t[fg], t[bg])
        ok = r >= 4.5
        all_ok = all_ok and ok
        rows.append({"fg": f"--{fg}", "bg": f"--{bg}", "fg_hex": t[fg], "bg_hex": t[bg], "ratio": r, "pass_4_5": ok})
    out["themes"][tname] = rows
out["all_pass_4_5"] = all_ok
dest = ROOT / "docs/design/CONTRAST.json"
dest.write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
fails = [(t, r) for t, rows in out["themes"].items() for r in rows if not r["pass_4_5"]]
print("all_pass_4_5:", all_ok, "fails:", fails)
print("min ratio:", min(r["ratio"] for rows in out["themes"].values() for r in rows))