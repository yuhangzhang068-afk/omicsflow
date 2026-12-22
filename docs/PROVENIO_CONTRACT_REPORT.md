# Provenio × OmicsFlow 适配器契约测试记录（T8，2026-12-18）

对象：同级仓库 `../provenio`（HEAD `edb7452` 附近，工作区另有 Provenio 自己的未提交 T8 改动，本报告不修改其源码）；本机 CLI `.venv/bin/omicsflow` 自动被发现（`provenio.adapters.omicsflow.find_executable()` 未设 `OMICSFLOW_BIN` 时回退 `../omicsflow/.venv/bin/omicsflow`）。

## 1. 命令与结果

```bash
cd ../provenio
.venv/bin/python -m pytest \
  tests/contract/test_omicsflow_adapter.py \
  tests/contract/test_omicsflow_gate.py \
  tests/contract/test_zero_write.py \
  tests/contract/test_mcp_stdio.py \
  tests/unit/test_s6_e0.py -q -rs
```

结果：**13 passed, 1 skipped**（12.96 s）。
- skip 项：`test_oneclick_from_empty_archive_to_deliverable_crate` —— 因 OmicsFlow gate 已就绪（不再是 synthetic placeholder），该用例自述「需按真实数据集另行联调」而跳过；这是 Provenio 测试代码的显式 skip，不是失败。
- 实跑通过项包含：`test_real_omicsflow_differential_contract`（200 基因×6 样本合成 counts → 检出≥8/16 人工放大基因、方向正确、engine.json/observations.tsv/contrasts.yaml 写出）；`test_gate_catalog_matches_real_omicsflow_state_without_leaking_paths`（catalog 无本地路径泄漏）；`tests/unit/test_s6_e0.py` 四个旧交付包真实读取（figures/pngs 数：amplicon 18、metabolomics 13、rnaseq 15、omt 2）；`test_scrna_spatial_cli_contract_args`；zero-write / MCP stdio 契约。

## 2. 新模态真实交付包适配（本地 demo_ready）

在 `demo_ready/` 增加两个本地真实交付包（gitignored，公开数据演练）：
- `demo_ready/scrna_pbmc3k/delivery`（PBMC3k，21 图，99/99 claims）
- `demo_ready/spatial_dlpfc/delivery`（DLPFC 151673，20 图，32/32 claims；复制自 `gate_sp_final`）

用 Provenio `inspect_package` 实测：
- `scrna_pbmc3k`：`modality=scrna`，`delivery_present=True`，`figure_count=21`，`png_exists=21`，`report_path=…/delivery/report.html`；
- `spatial_dlpfc`：`modality=spatial`，`delivery_present=True`，`figure_count=20`，`png_exists=20`，`report_path=…/delivery/report.html`。

修复的对接字段：T7 scrna/spatial 的 `figures_manifest.json` 原只有 `path`/`pdf`，Provenio 读 `file_png`/`file_pdf` 得 0 图；已在生成端同时写 `file_png`/`file_pdf` 别名（保留 `path`/`pdf`，不改名），见 `docs/CROSSCHECK_FIELD_RESPONSE.md`。

## 3. 已知外部项（不属于 OmicsFlow 适配器）

全量 `pytest tests/contract` 另有 2 项与本次 OmicsFlow 适配无关的失败（Provenio 仓库自身处于 T8 施工中）：
- `tests/contract/test_openapi_contract.py`：Provenio 新 API 路径（seal/lineage/history 等）未同步到其前端类型；
- `tests/contract/test_crosscheck_adapter.py`：Provenio 绑定校验与当前 `../agent-crosscheck` 版本行为不一致（需 Provenio 侧适配/锁版本）。
本报告不将它们记为 OmicsFlow 契约失败，也不修改 Provenio 文件；建议由 Provenio 的 T8 负责人处理并在其仓库复测。
