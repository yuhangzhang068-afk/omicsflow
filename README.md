# OmicsFlow

给做转录组等组学分析的课题组和测序服务用的本机工具：计数矩阵或 FASTQ 加样本表，一条命令生成带校验清单的交付包和报告；分析前检查设计能否回答问题，分析后独立回查报告里的数字与方向。

![报告第一页](docs/images/report_1.png)

## 怎么打开

```bash
uv venv --python 3.13 .venv && uv pip install --python .venv/bin/python -e .
.venv/bin/omicsflow demo --out deliverables/demo            # 公开小鼠示例数据：差异分析 → 富集 → 交付包 → 报告
.venv/bin/omicsflow agent audit --package deliverables/demo # 分析后回查
```

网页工作台：`pip install -e '.[web]'` 后运行 `omicsflow serve`（只监听 127.0.0.1）。版本 0.3.0，更新 2026-12-25。

## 能做什么

- **交付包**：编号目录、中英文报告、逐文件 sha256 清单；bulk RNA-seq、16S、代谢组、单细胞、空间转录组、bulk+单细胞联合六条路径。
- **FASTQ 入口**：fastp → salmon → 差异分析 → 报告，一条命令。
- **分析 Agent（`omicsflow agent`）**：`plan` 在分析前识别混杂、伪重复、单重复和未建模的配对；`run` 调用现成流程；`custom` 把个性化分析交给 Codex / Claude Code 并在沙箱内记录；`audit` 分析后重算方向与数字、核对文件哈希。
- **本机离线**：数据留在本机，不依赖付费 API。

## 技术亮点

- 报告里的每个数字与结果表同源，agent-crosscheck 逐条核对（演示包 24/24 核实）。
- 设计把关规则固定、可复查：完全混杂拦截，近似混杂给出协变量建议，真实数据 GSE52778 的供者配对被识别。
- 分析后回查：由归一化计数独立重算方向，Provenio 哈希基线，数字回查到结果表的行与列。
- 预登记验证：对 GSE60450 预先写定 13 项判据，11 项一致。

## 已通过的检查

- 531 项单元测试；`scripts/accept_t1.py` 38 项（六条路径在公开数据上的验收）。
- 真实 GSE60450（12 个样本、3 个对比、约 2600 个文件）分析后回查 13 项全部通过，crosscheck 32/32。
- FASTQ 入口在 GSE60450 上完成：12 个样本约 2.2 小时，峰值内存 3.9 GB（16 GB 笔记本）。
- 干净克隆后 `omicsflow demo` 6.4 秒完成。

## 后续方向

在内存更大的机器上用真实数据运行基因组比对层（STAR / rMATS / bcftools）；用第二个公开数据集 GSE52778 复现；编码 Agent 按任务单自动编写分析脚本；与“直接使用编码 Agent”的对照评测。

[DELIVERY.md](DELIVERY.md) · [CHANGELOG.md](CHANGELOG.md) · MIT，© 2026 张宇航
