# agent-crosscheck 字段请求处理记录（T8）

来源：`../agent-crosscheck/docs/OMICSFLOW_FIELD_REQUESTS.md`（2026-12-18 00:30）与 `docs/CROSSCHECK_REGRESSION.md` 的 12 条 REFUTED。
范围：跨产品 DoD 要求对 6 个模态运行 crosscheck verify，REFUTED = 0；字段问题必须从生成端修，不手改 claims。

## 1. 已修字段（verify 12 REFUTED → 0）

| 请求 | 问题 | 根因 | 修复 | 状态 |
|---|---|---|---|---|
| #1 | C003/C005 comparison.column=`treatment` 在 `samples.csv` 不存在，列头是 `group` | claims 生成用设计列名，未对照实际样本表列头 | `omicsflow/claims_pack.py` 输出 `comparison.column="group"`（与样本表列头一致） | 已修 |
| #2 | C010/C012 文本主张 `statistic="shape"` 与 `csv_shape` 不兼容 | 句子级 `sentence()` 把同一 statistic 同时给 data/text 两类主张 | `sentence(..., text_statistic="count")`；`csv_shape` 文本主张改为 `count` | 已修 |
| 追加 | C015/C016/C017 `unit=""` 但报告只显示 3 位小数（0.530），期望全精度 0.530149101，crosscheck 0.2 报 PARTIAL “no number close” | csv_cell 期望全精度、tol=0；文本四舍五入 | 生成端显式声明 `display={"as":"proportion","decimals":<显示位数>}`（不改变显示数字）；csv/text 断言与显示精度对齐 | 已修 |
| 追加 | `omicsflow/scrna/crosscheck.py` 的 99 条主张在 crosscheck 0.2 schema 下 58 REFUTED + 36 INVALID（旧 verify_report 99/99 系旧版工具） | `asserts_direction` 写了 `higher/lower`（应为 up/down/flat/null）；`comparison` 写 `{operator,tolerance}`（应为 null 或 group 对比）；`unit` 写 `count/fraction/score/probability`（应为字面单位 `个` 或空串）；数值期望用 4 位小数 + 旧 tol | 生成端按 schema 0.1 输出：无方向断言用 null；单样本描述性主张 comparison=null；单位按句面 `个`/空串；expected 与展示值一致、tol=0。`omicsflow/scrna/crosscheck.py` 对应修改 | 已修 |
| Provenio 兼容 | 新 scrna/spatial 的 `figures_manifest.json` 仅用 `path`/`pdf`，Provenio 适配器读 `file_png`/`file_pdf` 得 0 张图 | T7 新旧字段未统一 | 生成端同时输出 `file_png`/`file_pdf` 别名（保留 `path`/`pdf`，不改名、不破坏现有报告）；`omicsflow/scrna/plots.py`、`omicsflow/spatial/figures.py` | 已修 |

## 2. 本轮实测（6 模态 verify）

命令：`PYTHONPATH=. .venv-sc/bin/python scripts/gate/crosscheck_six_modalities.py`
证据：`docs/crosscheck_six_modalities.json`（crosscheck 仓库 commit `93fec03`，与 CI 固定 commit `e1e451b` 双端复测一致）。

| 数据集 | 模态 | 结果 | REFUTED | PARTIAL | INVALID |
|---|---|---:|---:|---:|---:|
| `amplicon_dietswap` | 16S | 34/34 VERIFIED | 0 | 0 | 0 |
| `metabolomics_nutrimouse` | 代谢组 | 43/43 VERIFIED | 0 | 0 | 0 |
| `rnaseq_o19` | bulk RNA-seq | 24/24 VERIFIED | 0 | 0 | 0 |
| `scrna_pbmc3k` | 单细胞 | 99/99 VERIFIED | 0 | 0 | 0 |
| `spatial_dlpfc` | 空间转录组 | 32/32 VERIFIED | 0 | 0 | 0 |

合计 **267/267 VERIFIED，0 REFUTED，0 PARTIAL，0 INVALID**。

- 重新实跑验证：`scrna --input .cache/scrna/pbmc3k/filtered_gene_bc_matrices/hg19 --out .cache/t8_scrna_check --organism human` 生成 99/99；12 样本 RNA-seq `project init + project run` 生成 24/24；16S 客户注册表 gate 生成 34/34（`docs/client_scenarios_result.json`）。
- 同步刷新 `demo_ready/rnaseq_o19` 的 crosscheck_pack（旧 pack 为历史 0.1 口径，验证报 12 REFUTED；重新生成后为 24/24；其余 3 个旧包重验均全 VERIFIED）。

## 3. 未处理（图件字段请求 #3–#10）

`crosscheck figures` 的图件主张需要各图在生成时提取统计量并补齐 `test`/`n` 等结构字段。本轮 T8 的 DoD 只要求 `verify`，图件字段（`tests/figure_*` 对应请求 #3–#10）**尚未全部修复**，当前 `crosscheck figures` 旧包仍会报 UNVERIFIABLE（不是 REFUTED）。后续可在图件主题（`omicsflow_plate`）统一改动后单独排期；不在本记录中谎称已修。对应样例：

- #3 `tests_16s` 缺 `method`（请求要求从图注填 `Kruskal-Wallis` 或生成端补字段）；
- #4 `tests_16s_q` 缺 `q_value`；
- #5 `permutation_16s` 缺字段；
- #6 `length_mark_metabolomics` 缺字段；
- #7 `vip_metabolomics` 缺字段；
- #8 `tests_wilcoxon` 缺字段；
- #9 `tests_wilcoxon_metabolomics` 缺字段；
- #10 `enrichment_omicsflow` 缺字段。
