"""T8-A5 `omicsflow_plate` 主题配置与双端读取测试。

R 与 Python 必须读取同一份 JSON 配置；分类色板 ≤8 色固定顺序、色盲友好；
连续/发散色板各只有一套；字体随仓库分发并登记 OFL 许可证。
"""
from __future__ import annotations

import json
import subprocess
import sys
import unittest
from pathlib import Path

from omicsflow import theme

REPO = Path(__file__).resolve().parents[1]
THEME_JSON = REPO / "docs" / "design" / "theme" / "omicsflow_plate.json"


class TestPlateTheme(unittest.TestCase):
    def test_config_loads_and_keys_present(self):
        cfg = theme.load_theme()
        for key in ("fonts", "type_scale", "colors", "line", "markers", "axes",
                    "legend", "panel", "caption_template", "figure"):
            self.assertIn(key, cfg)

    def test_categorical_palette_at_most_eight_fixed_order(self):
        palette = theme.categorical_palette()
        self.assertGreaterEqual(len(palette), 2)
        self.assertLessEqual(len(palette), 8)
        # 固定顺序：同一序号两次取色一致
        self.assertEqual(theme.categorical(3), palette[3])
        # 循环回绕
        self.assertEqual(theme.categorical(len(palette) + 1), palette[1])
        # 颜色为合法十六进制
        for color in palette:
            self.assertRegex(color, r"^#[0-9A-Fa-f]{6}$")

    def test_single_continuous_and_single_diverging_cmap(self):
        cfg = theme.load_theme()
        self.assertGreaterEqual(len(cfg["colors"]["continuous"]["stops"]), 3)
        self.assertGreaterEqual(len(cfg["colors"]["diverging"]["stops"]), 3)
        # 两套色板名称不同、互不混用
        self.assertNotEqual(theme.continuous_cmap().name, theme.diverging_cmap().name)

    def test_semantic_colors_present(self):
        self.assertRegex(theme.up_color(), r"^#")
        self.assertRegex(theme.down_color(), r"^#")
        self.assertRegex(theme.neutral_color(), r"^#")
        self.assertNotEqual(theme.up_color(), theme.down_color())

    def test_bundled_font_files_exist_with_license(self):
        cfg = theme.load_theme()
        files = []
        for block in (cfg["fonts"]["latin"], cfg["fonts"]["cjk"]):
            files.extend(block["files"].values())
        self.assertTrue(files, "主题至少登记一款字体")
        for rel in files:
            self.assertTrue((REPO / rel).is_file(), f"字体缺失：{rel}")
        # OFL 许可证文本随仓库
        self.assertTrue((REPO / "assets/fonts/NotoSansSC-OFL.txt").is_file())
        self.assertTrue((REPO / "assets/fonts/IBMPlexSans-OFL.txt").is_file())

    def test_apply_rcparams_sets_font_stack(self):
        import matplotlib.pyplot as plt
        theme.apply_rcparams(plt)
        self.assertIn("Noto Sans SC", plt.rcParams["font.family"])
        self.assertEqual(plt.rcParams["figure.dpi"], cfg_dpi())

    def test_r_loader_reads_same_json(self):
        """R 侧读取同一份 JSON：分类色板长度与 up/down 语义色必须与 Python 一致。"""
        rscript = REPO / "scripts" / "theme" / "omicsflow_plate.R"
        if not rscript.is_file():
            self.skipTest("R 主题加载脚本尚未就位")
        code = (
            'source("%s"); '
            'cat(length(plate_palette()), ",", plate_color("up"), ",", plate_color("down"))'
            % str(rscript).replace("\\", "/")
        )
        try:
            out = subprocess.run(["Rscript", "-e", code], capture_output=True, text=True,
                                 timeout=60, cwd=str(REPO))
        except FileNotFoundError:
            self.skipTest("Rscript 不可用")
        if out.returncode != 0:
            self.fail("R 主题加载失败：\n" + out.stderr[-800:])
        length, up, down = [x.strip() for x in out.stdout.strip().split(",")]
        self.assertEqual(int(length), len(theme.categorical_palette()))
        self.assertEqual(up, theme.up_color())
        self.assertEqual(down, theme.down_color())

    def test_figure_spec_unified(self):
        spec = theme.figure_spec()
        self.assertEqual(spec["dpi"], 300)
        self.assertIn("width_in", spec)
        self.assertIn("height_in", spec)


def cfg_dpi():
    return int(theme.load_theme()["figure"]["dpi"])


if __name__ == "__main__":
    unittest.main()
