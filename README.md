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
- **与原论文比对**：GSE60450 预登记 13 项判据，11 项一致，2 项不一致（原因写在 `docs/VALIDATION_GSE60450.md`）。
- 531 项单元测试通过。

## 已完成 / 范围之外 / 后续方向

| 已完成 | 范围之外（有意识的取舍） | 后续方向 |
|---|---|---|
| 六条组学路径的交付包与验收（38 项）；分析 Agent 的设计把关与回查；FASTQ→报告入口；与原论文的预登记比对；531 项单测 | 基因组比对层（STAR / rMATS / bcftools）：有代码与测试，没有在真实数据上端到端跑过，本机 16 GB 内存和外置盘读写撑不住索引构建；新抗原前半段只在极小公开数据上跑通；不接付费 API，不做云端部署 | 在内存更大的机器上跑通比对层；第二数据集 GSE52778 的预登记判据已写好，结果待在新机器上跑出；用独立题库评测“加核对层 vs 裸用编码 Agent” |

诚实说明：没有让编码 Agent 在无人值守下按任务单自动写脚本并跑通（`agent custom` 只验证了任务单与沙箱）；混杂检测只能看样本表里写出的列，方向重算只比符号；没有做过真人试用与观感终审。

## 更多

[DELIVERY.md](DELIVERY.md)（实测证据与未验证项）· [完整说明](docs/README_FULL.md) · [中文说明](README.zh-CN.md) · [公开内容检查](docs/PUBLIC_CHECK.md) · MIT，© 2026 张宇航
