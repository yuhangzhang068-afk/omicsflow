# 公开数据集一键通关验收（Public Dataset Gate）

`omicsflow gate` 用**运行前已提交**的预登记标准和预算，在 4 个公开数据集上跑完整 OmicsFlow 链路
（输入校验 → QC → 分析 → 交付包 → 中英报告 → agent-crosscheck 数值核对 → R 参考实现对照 → 两次运行复现 → 耗时/内存预算），
逐数据集输出 PASS/FAIL 与根因。完整结果见 `docs/GATE_REPORT.md` / `docs/GATE_REPORT.json`（由本次运行生成）。

## 命令

```bash
omicsflow gate --registry datasets/gate_registry.json --out .cache/gate --report-dir .
# 只跑其中一个数据集：
omicsflow gate --registry datasets/gate_registry.json --dataset metabolomics_nutrimouse --out .cache/gate --report-dir .
```

- `--registry`：预登记登记表（默认 `datasets/gate_registry.json`）
- `--out`：每个数据集的 worker 输出根目录（默认 `.cache/gate`）
- `--report-dir`：`gate_report.md/json` 写到哪里（默认当前目录）
- `--dataset`：可选，限定只跑某个 `id`
- 退出码：全部通过为 0，有数据集未通过为 3；任一标准不通过即 FAIL，绝不静默放宽。
- 子进程隔离：每个数据集由独立 worker 子进程执行两次（run1 交付 + run2 复现），父进程比较参数与文件哈希、统计峰值 RSS 与耗时。

## 预登记规则

`datasets/gate_registry.json` 在首次运行前单独提交（commit `3c4e273`），运行后没有为了通过修改标准。
每个数据集登记：来源、许可证、体积、模态、输入文件 sha256、通过标准、参考实现、时间/内存预算。
标准包括：输入校验通过、QC 结论记录、交付包完整（编号目录+readme+哈希+delivery.json+result_tree.html）、
中英报告含自动方法学与软件版本、crosscheck `REFUTED=0` 且结构化字段完整、R 参考实现一致、两次运行参数与输出哈希一致、耗时与内存不超预算。

## 本轮结果（2026-12-16，OmicsFlow 0.2.0）

| 数据集 | 模态 | 结果 | 数值核对 | 单次耗时 / 预算 | 峰值 RSS / 预算 |
|---|---|---|---:|---|---|
| rnaseq_o19 | RNA-seq | PASS | 24/24 VERIFIED，0 REFUTED | 46.08 s / 240 s | 1868.5 MiB / 4096 MiB |
| amplicon_dietswap | 16S | PASS | 32/34 VERIFIED，0 REFUTED，2 PARTIAL | 18.1 s / 120 s | 119.1 MiB / 2048 MiB |
| metabolomics_nutrimouse | 代谢组 | PASS | 39/43 VERIFIED，0 REFUTED，4 PARTIAL | 6.28 s / 60 s | 200.4 MiB / 1024 MiB |

- **PARTIAL 的含义**：新版 agent-crosscheck（0.2.0）对 `file_hash` / `csv_shape` 这类没有数值 `unit` 维度的断言返回 PARTIAL（sha256/shape 本身匹配，只是“单位”维度不可核），不是 REFUTED；全部明细与原因逐条列在 `gate_report.md`。RNA-seq 的 24 条 claims 全部 VERIFIED。
- **RNA-seq 低功效例外**：PyDESeq2 vs edgeR 的显著集合 Jaccard=0（45 vs 0 个显著基因），按预登记记为 `not_evaluable_low_power`，未放宽阈值；DESeq2 对照 Spearman=1.0000、Jaccard=0.9565。
- **16S**：vegan Bray/Jaccard/Aitchison 的 pseudo-F 与 R² 三位小数一致、p 差 ≤0.10；四个 R 差异方法均完成，ALDEx2 效应方向已修正后共识阳性 70 个（修复前为 15 个）；保留 `W_NO_NEGATIVE_CONTROL`。
- **代谢组**：R lm 对照 max|log2FC 差|=4.832e-7、p 差 2.30e-15、q 差 2.39e-15、显著集合 Jaccard=1.0；PLS-DA 平衡准确率 0.95、Q² 0.797。

## 待批准下载（本轮不下载、不计入通过率）

- **airway（Bioconductor / GEO GSE52778）**：GEO 页面仅有 FPKM/Cuffdiff，无原始 counts；需用户批准下载 Bioconductor 包（约 10 MB）。
- **公开代谢组 MetaboLights 条目**：尚未选定具体 MTBLS 编号，需先选定并获批准下载。

## 依赖与可重复性

- crosscheck 使用同机 sibling 仓库 `agent-crosscheck` 0.2.0（可用 `CROSSCHECK_DIR` 指定）；旧的 0.1 schema 会拒绝新增的 `comparison/unit/asserts_direction/design/statistic` 字段。
- 结果可复现处理：MaAsLin2 日志时间戳/临时路径不纳入交付哈希；RNA 交付副本剥离 engine 计时并把 HTML 中绝对路径替换为相对标签；这些处理均记录在各交付包 `0.SupFile/provenance.json` 或报告内。
- 配套交付：`benchmark_pack/`（4 个公开任务，每个任务可复制提示词、输入、参考输出/图/指标）与 `docs/CLIENT_DRILL.md`（合同→接收清单→校验→gate→交付包方法学→销毁记录演练，实测约 7.94 秒）。
