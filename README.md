# OmicsFlow

**一句话**：给做转录组等组学分析的人（课题组、测序服务）用的本机工具——计数矩阵或 FASTQ 加样本表，一条命令变成带校验清单的交付包和报告；分析前检查设计能否回答问题，分析后独立回查报告里的数字与方向。

版本 0.3.0 · 更新 2026-12-25 · 最近更新：`omicsflow agent`（设计把关与分析后回查）、FASTQ 入口、`--batch-column`、网页示例文字修正。

![报告第一页](docs/images/report_1.png)

## 怎么打开

```bash
uv venv --python 3.13 .venv && uv pip install --python .venv/bin/python -e .
.venv/bin/omicsflow demo --out deliverables/demo            # 公开小鼠数据：差异分析 → 富集 → 交付包 → 报告
.venv/bin/omicsflow agent audit --package deliverables/demo # 分析后回查
```

本机网页工作台：`pip install -e '.[web]'` 后运行 `omicsflow serve`（只监听 127.0.0.1）。

## 做到哪

- **分析 Agent（`omicsflow agent`）**：`plan` 在分析前拦截混杂（批次与分组完全重合）、伪重复、单重复，并发现未建模的配对（真实数据 GSE52778 的供者配对被识别）；`audit` 由归一化计数重算方向、重算显著基因数并对照报告句子、核对文件哈希、回查数字。真实 GSE60450（12 个样本，3 个对比）回查 13 项全部通过。
- **交付包**：bulk RNA-seq、16S、代谢组、单细胞、空间转录组、bulk+单细胞联合，六条路径各用公开数据跑通，验收脚本 `scripts/accept_t1.py` 38 项通过。
- **FASTQ 入口**：fastp → salmon → 差异分析 → 报告；GSE60450 实测 12 个样本约 2.2 小时、峰值内存 3.9 GB（16 GB 笔记本）。
- **与原论文比对**：GSE60450 预登记 13 项判据，11 项一致，2 项存在差异（原因写在 `docs/VALIDATION_GSE60450.md`）。
- 531 项单元测试通过。

## 当前阶段：已完成 / 范围 / 后续方向

| 已完成 | 范围 | 后续方向 |
|---|---|---|
| 六条组学路径的交付包与验收（38 项）；分析 Agent 的设计把关与回查；FASTQ→报告入口；与原论文的预登记比对；531 项单元测试 | 本机离线运行的方案与原型：基因组比对层（STAR / rMATS / bcftools）已有代码与测试，在 16 GB 笔记本上以小数据验证；新抗原前半段在小型公开数据上演示；不依赖付费 API，不含云端部署 | 在内存更大的机器上用真实数据跑通比对层；用第二个公开数据集（GSE52778，判据已预登记）做同一提交的复现；用独立题库评测“加核对层”与“直接使用编码 Agent”的差别；编码 Agent 按任务单自动编写分析脚本的流程（`agent custom` 已提供任务单与沙箱） |

分析 Agent 的检查对象是样本表里记录的列；方向重算比较符号，可扩展为比较幅度。

## 更多

[DELIVERY.md](DELIVERY.md)（实测证据与验证计划）· [完整说明](docs/README_FULL.md) · [中文说明](README.zh-CN.md) · MIT，© 2026 张宇航
