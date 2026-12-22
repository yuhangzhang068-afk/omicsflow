#!/usr/bin/env python3
"""Build docs/design/CONTACT_SHEET_MODALITIES.png — one core page per modality (6 modalities).

Source shots come from tests/e2e/run_modality_shots.mjs (real gate delivery reports, 1440 wide).
"""
from __future__ import annotations

import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[1]
SHOTS = ROOT / "docs/screenshots/2026-12-18"
OUT = ROOT / "docs/design/CONTACT_SHEET_MODALITIES.png"

PAPER, INK, MUTED, RULE, ACCENT = "#f0e6d2", "#181715", "#67635a", "#b3ab98", "#8c2f1b"

ZH = {
    "scrna": "单细胞转录组",
    "spatial": "空间转录组",
    "rnaseq": "批量 RNA-seq",
    "amplicon": "16S 扩增子",
    "metabolomics": "代谢组",
    "multi_omics": "多组学（MultiOmics-GL）",
}
ORDER = ["scrna", "spatial", "rnaseq", "amplicon", "metabolomics", "multi_omics"]


def font(size: int) -> ImageFont.FreeTypeFont:
    for path in ("/System/Library/Fonts/PingFang.ttc",
                 "/System/Library/Fonts/Hiragino Sans GB.ttc"):
        try:
            return ImageFont.truetype(path, size)
        except Exception:
            continue
    return ImageFont.load_default()


def main() -> int:
    meta = json.loads((SHOTS / "modality_shots_report.json").read_text(encoding="utf-8"))
    by_key = {s["key"]: s for s in meta["shots"]}
    missing = [k for k in ORDER if k not in by_key]
    if missing:
        raise SystemExit(f"missing shots: {missing}")

    cell_w, pad, label_h = 620, 26, 46
    head_h, foot_h = 96, 54
    cols, rows = 3, 2
    sample = Image.open(SHOTS / by_key[ORDER[0]]["file"].split("/")[-1])
    cell_h = round(sample.height * cell_w / sample.width)

    width = pad + cols * (cell_w + pad)
    height = head_h + rows * (label_h + cell_h + pad) + foot_h
    sheet = Image.new("RGB", (width, height), PAPER)
    d = ImageDraw.Draw(sheet)

    d.text((pad, 26), "OmicsFlow · 六个模态的核心页", fill=INK, font=font(30))
    d.text((pad, 66),
           "每个模态取一个代表性 gate 交付报告的首屏（真实运行产物，1440 宽截取）",
           fill=MUTED, font=font(15))
    d.line([(pad, head_h - 8), (width - pad, head_h - 8)], fill=INK, width=2)

    for i, key in enumerate(ORDER):
        shot = by_key[key]
        col, row = i % cols, i // cols
        x = pad + col * (cell_w + pad)
        y = head_h + row * (label_h + cell_h + pad)
        d.text((x, y + 4), f"{i + 1:02d}", fill=ACCENT, font=font(20))
        d.text((x + 34, y + 2), ZH[key], fill=INK, font=font(19))
        d.text((x + 34, y + 26), f"{shot['modality']} · {shot['dataset']}", fill=MUTED, font=font(13))
        img = Image.open(SHOTS / Path(shot["file"]).name).convert("RGB")
        img = img.resize((cell_w, cell_h), Image.LANCZOS)
        sheet.paste(img, (x, y + label_h))
        d.rectangle([x - 1, y + label_h - 1, x + cell_w, y + label_h + cell_h], outline=RULE, width=1)

    d.line([(pad, height - foot_h + 6), (width - pad, height - foot_h + 6)], fill=RULE, width=1)
    d.text((pad, height - foot_h + 16),
           f"来源：{meta['captured_at'][:10]} · tests/e2e/run_modality_shots.mjs · "
           f"报告路径见 docs/screenshots/2026-12-18/modality_shots_report.json",
           fill=MUTED, font=font(13))
    sheet.save(OUT, optimize=True)
    print("wrote", OUT, sheet.size)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
