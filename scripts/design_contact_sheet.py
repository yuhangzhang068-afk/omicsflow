#!/usr/bin/env python3
"""Build docs/design/CONTACT_SHEET.png from docs/screenshots/2026-12-18/ (9 pages × 1440/390 × light/dark)."""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
SHOTS = ROOT / "docs/screenshots/2026-12-18"
OUT = ROOT / "docs/design/CONTACT_SHEET.png"
PAGES = [("wizard", "P1 新建分析 · 向导长卷"), ("run", "P2 运行页 · 实验记录页"), ("gallery", "P3 结果 · 图版墙"),
         ("viewer", "P4 图版检视 Plate Viewer"), ("archive", "P5 交付目录浏览器"), ("tables", "P6 表格校样"),
         ("interactive", "P7 交互图"), ("compat", "P8 与诺禾对照账页"), ("settings", "P9 设置 · 版权页")]

def load(name, w):
    im = Image.open(SHOTS / name).convert("RGB")
    h = round(im.height * w / im.width)
    return im.resize((w, h), Image.LANCZOS)

W1, W2 = 430, 150
pad, label_h = 14, 26
cols = W1 * 2 + W2 * 2 + pad * 5
row_h = max(round(950 * W1 / 1440), round(844 * W2 / 390)) + label_h + pad
sheet = Image.new("RGB", (cols, pad + row_h * len(PAGES) + pad), "#e9e5db")
d = ImageDraw.Draw(sheet)
try:
    font = ImageFont.truetype("/System/Library/Fonts/PingFang.ttc", 15)
    fsmall = ImageFont.truetype("/System/Library/Fonts/PingFang.ttc", 11)
except Exception:
    font = ImageFont.load_default(); fsmall = font
for i, (key, label) in enumerate(PAGES):
    y = pad + i * row_h
    d.text((pad, y + 3), f"{label}   —   1440 light / 1440 dark / 390 light / 390 dark", fill="#181715", font=font)
    x = pad
    for theme, w in (("light", W1), ("dark", W1), ("light", W2), ("dark", W2)):
        im = load(f"{key}_1440_{theme}.png" if w == W1 else f"{key}_390_{theme}.png", w)
        sheet.paste(im, (x, y + label_h))
        x += w + pad
sheet.save(OUT, optimize=True)
print("wrote", OUT, sheet.size)