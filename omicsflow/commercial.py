"""Commercial delivery templates and quote estimator (OP 5.2, 5.3, 5.5).

Templates are plain Markdown with fill-in fields; the quote estimator is a transparent,
adjustable worksheet (defaults are examples, not market prices).
"""

from __future__ import annotations

from .errors import OmicsFlowError, Severity

import hashlib
import json
from pathlib import Path

import yaml


class CommercialError(OmicsFlowError, RuntimeError):
    code = "E_COMMERCIAL"
    severity = Severity.NEEDS_HUMAN
    hint = "检查样本数、分析类型、复杂度选项或费率文件"


ANALYSES = {
    "rnaseq": {"base": 1500.0, "per_sample": 60.0, "label": "RNA-seq 差异分析（计数矩阵→差异+交付）",
               "assumptions": "输入为已给定的计数矩阵；不含测序与湿实验。"},
    "enrichment": {"base": 800.0, "per_sample": 0.0, "label": "基因集富集（GSEA prerank，离线 GMT）",
                   "assumptions": "使用已校验的 MSigDB Hallmark 或 GO GMT；KEGG 需客户自备有许可的 GMT。"},
    "amplicon": {"base": 1200.0, "per_sample": 90.0, "label": "16S 扩增子下游（多样性与四方法差异丰度共识）",
                 "assumptions": "含 R 端四方法（ANCOM-BC2/MaAsLin2/LinDA/ALDEx2）；不含 DADA2/ampliseq 上游。"},
    "metabolomics": {"base": 1500.0, "per_sample": 80.0, "label": "代谢组（插补/PQN/QC/线性与比值/PLS-DA/通路）",
                     "assumptions": "需要客户提供定量表、样本表、比值与通路表；不内置通路库。"},
    "scrna": {"base": 4500.0, "per_sample": 350.0, "label": "单细胞转录组（QC/聚类/注释/伪批量差异/交付）",
              "assumptions": "--samples 按生物学样本数计（不是细胞数）；输入为计数矩阵或 10x 矩阵，不含 FASTQ 上游；含 ≤5 万细胞；>10 万细胞或深挖掘按 complex。"},
    "spatial": {"base": 4500.0, "per_sample": 0.0, "label": "空间转录组（Visium spot 级 QC/空间域/SVG/邻域/交付）",
                "assumptions": "--samples 按切片数计；仅支持 10x Visium spot 级；去卷积需客户提供单细胞参考；不含 FASTQ/Spaceranger 上游；Visium HD/Slide-seq 不在范围。"},
}

# 工时模型（人时估算，仅用于报价透明度；不是自动排期承诺）
LABOR_HOURS = {
    "rnaseq": {"base_hours": 4.0, "per_sample_hours": 0.25},
    "enrichment": {"base_hours": 2.0, "per_sample_hours": 0.0},
    "amplicon": {"base_hours": 4.0, "per_sample_hours": 0.15},
    "metabolomics": {"base_hours": 4.0, "per_sample_hours": 0.25},
    "scrna": {"base_hours": 10.0, "per_sample_hours": 0.75},
    "spatial": {"base_hours": 10.0, "per_sample_hours": 2.0},
}
COMPLEXITY = {"basic": 0.8, "standard": 1.0, "complex": 1.5}
DEFAULT_HOUR_RATE = 500.0

_INTAKE = """# 数据接收清单（{project}）

客户：{client}　日期：{date}

## 1. 交付内容清点
- [ ] 样本表（sample, group 及协变量列；每个样本一行，无重复样本名）
- [ ] 计数矩阵 / 特征表（首列 feature_id；整数计数或定量值；注明缺失值表示法）
- [ ] 分组与对比定义（目标组 vs 对照组；多因素设计的批次/时间点列）
- [ ] 物种、参考基因组/注释版本（RNA-seq）或 16S 区域/分类器（扩增子）
- [ ] 已知质控样本、阴性对照、空白对照信息（如有）
- [ ] 客户特殊要求（阈值、图表、报告语言 zh/en）

## 2. 数据可用性与合规
- [ ] 数据来源与使用许可已确认（客户自有数据或公开数据集；注明许可）
- [ ] 确认不包含需要识别的个人隐私信息
- [ ] 确认 OmicsFlow 默认本地离线运行；除非客户书面同意，数据不传给任何外部 AI

## 3. 范围确认
- [ ] 分析类型：{analyses}
- [ ] 交付格式：交付包（编号目录+sha256+报告+结果表）与语言（中/英/双语）
- [ ] 不在范围内的内容已在《范围声明》中列明

## 4. 接收确认
- 接收人：______　客户确认：______　日期：______
"""

_SCOPE = """# 范围声明（{project}）

## 包含的分析（仅限已验证范围）
{included}

## 不包含 / 未验证内容
- 上游测序流程（nf-core/rnaseq、nf-core/ampliseq 或 DADA2 容器）默认不运行，除非另行约定并完成验证。
- 不生成生物学结论，不提供临床诊断或医疗建议；生物学解读由客户/项目负责人撰写。
- 未经验证的分析类型不列入交付；已标记 [~] 的论文数字回归需客户或 Claude 另行执行。
- KEGG 等许可受限数据库不内置；客户需自行提供有权的本地 GMT。
- 不包含测序、湿实验、耗材与样本运输费用。

## 假设与限制
- 输入文件由客户按《数据接收清单》提供；数据格式错误会在校验阶段一次性列出并停止。
- 统计阈值为预登记默认值（见 docs/QC_RULES.md、docs/KNOWN_TRUTH_RULES.md、docs/AMPLICON_RULES.md、
  docs/METABOLOMICS_RULES.md），变更需要在《变更与重跑记录》中登记。
- 交付后 1 次范围内的重跑（因客户输入更正引起）可按约定执行；新增分析按新报价。

客户确认：______　日期：______
"""

_MANIFEST = """# 交付清单（{project}）

| 编号 | 文件 / 目录 | 说明 | 字节 | sha256（前16位） |
|---|---|---|---|---|
{rows}

## 交付前检查
- [ ] 各目录 readme.txt 与 result_tree.html 已生成
- [ ] delivery.json 记录的 sha256 与实际文件一致
- [ ] 报告已生成（report.html / report_en.html）
- [ ] 数值核对（可选）结果已记录，未运行时报告写“未运行”
- [ ] 样本级质控为 fail 时已告知“不建议交付”

交付人：______　客户签收：______　日期：______
"""

_CHANGE = """# 变更与重跑记录（{project}）

| 日期 | 版本/提交 | 变更内容 | 原因 | 影响文件 | 是否重跑 | 重跑命令 | 校验人 |
|---|---|---|---|---|---|---|---|
{rows}

说明：任何阈值、参数、输入或软件版本变化都必须在此登记；重跑后重新核对 delivery.json 与报告数字。
"""

_DESTRUCTION = """# 结项后数据销毁记录（{project}）

依据：客户协议约定与 `docs/DISCLAIMER.md`；OmicsFlow 默认本地离线处理。

## 1. 待销毁数据清单
| 数据 | 位置/设备 | 文件数 | 销毁前 sha256 | 销毁方式 | 销毁后确认 |
|---|---|---|---|---|---|
{rows}

## 2. 销毁方式
- [ ] 删除工作目录与交付副本（rm -rf / 回收站清空）
- [ ] 覆盖后删除（机械盘：多次覆写；SSD/云盘：加密擦除或服务商销毁证明）
- [ ] 清理备份、缓存、日志与临时文件
- [ ] 撤销共享链接与访问权限

## 3. 保留与例外
- 保留项（如有）：______（例如仅保留不含个体数据的汇总报告）
- 客户要求保留的数据：______

执行人：______　复核人：______　客户确认：______　完成日期：______
"""


def _today() -> str:
    import time
    return time.strftime("%Y-%m-%d")


def render_intake(project: str = "<项目>", client: str = "<客户>", analyses: str = "RNA-seq 差异分析") -> str:
    return _INTAKE.format(project=project, client=client, date=_today(), analyses=analyses)


def render_scope(project: str = "<项目>", included_analyses: list[str] | None = None) -> str:
    names = included_analyses or ["rnaseq", "enrichment"]
    lines = []
    for name in names:
        info = ANALYSES.get(name)
        if info:
            lines.append(f"- **{name}**：{info['label']}（{info['assumptions']}）")
        else:
            lines.append(f"- **{name}**")
    return _SCOPE.format(project=project, included="\n".join(lines))


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def render_manifest(project: str = "<项目>", package: str | Path | None = None) -> str:
    rows = []
    if package:
        root = Path(package)
        if not root.is_dir():
            raise CommercialError(f"交付包目录不存在：{root}")
        for path in sorted(root.rglob("*")):
            if path.is_file():
                rows.append(f"| {len(rows) + 1} | {path.relative_to(root).as_posix()} | 交付文件 | "
                            f"{path.stat().st_size} | {_sha256(path)[:16]} |")
    if not rows:
        rows = ["| 1 | 1.QC/ | 质控文件 | | |", "| 2 | 4.Differential/ | 差异结果 | | |",
                "| 3 | 6.Report/report.html | 报告 | | |"]
    return _MANIFEST.format(project=project, rows="\n".join(rows))


def render_change_log(project: str = "<项目>", entries: list[dict] | None = None) -> str:
    rows = []
    for e in entries or []:
        rows.append("| {date} | {version} | {change} | {reason} | {impact} | {rerun} | {command} | {checker} |".format(
            date=e.get("date", ""), version=e.get("version", ""), change=e.get("change", ""),
            reason=e.get("reason", ""), impact=e.get("impact", ""), rerun=e.get("rerun", ""),
            command=e.get("command", ""), checker=e.get("checker", "")))
    if not rows:
        rows = ["|  |  |  |  |  |  |  |  |", "|  |  |  |  |  |  |  |  |"]
    return _CHANGE.format(project=project, rows="\n".join(rows))


def render_destruction(project: str = "<项目>", items: list[str] | None = None) -> str:
    rows = []
    for item in items or []:
        rows.append(f"| {item} |  |  |  |  |  |")
    if not rows:
        rows = ["|  |  |  |  |  |  |", "|  |  |  |  |  |"]
    return _DESTRUCTION.format(project=project, rows="\n".join(rows))


def write_templates(out_dir: str | Path, project: str = "<项目>", client: str = "<客户>") -> list[Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    files = {
        "01_intake_checklist.md": render_intake(project, client),
        "02_scope_statement.md": render_scope(project),
        "03_delivery_manifest.md": render_manifest(project),
        "04_change_log.md": render_change_log(project),
        "05_data_destruction_record.md": render_destruction(project),
    }
    written = []
    for name, text in files.items():
        path = out / name
        path.write_text(text, encoding="utf-8")
        written.append(path)
    return written


def estimate_quote(samples: int, analyses: list[str], complexity: str = "standard",
                   hour_rate: float = DEFAULT_HOUR_RATE, extra_hours: float = 0.0,
                   currency: str = "CNY", rates: dict | None = None) -> dict:
    """Transparent quote: base + per-sample rates, complexity multiplier, optional expert hours."""
    if samples < 1:
        raise CommercialError("样本数必须 ≥ 1")
    if not analyses:
        raise CommercialError("至少选择一种分析类型")
    unknown = [a for a in analyses if a not in ANALYSES]
    if unknown:
        raise CommercialError(f"未知分析类型：{', '.join(unknown)}（可选：{', '.join(ANALYSES)}）")
    if complexity not in COMPLEXITY:
        raise CommercialError(f"未知复杂度：{complexity}（可选：{', '.join(COMPLEXITY)}）")
    custom = rates or {}
    items = []
    subtotal = 0.0
    for name in analyses:
        base_rate = ANALYSES[name]
        cfg = custom.get(name, {})
        base = float(cfg.get("base", base_rate["base"]))
        per_sample = float(cfg.get("per_sample", base_rate["per_sample"]))
        amount = base + per_sample * samples
        subtotal += amount
        items.append({"analysis": name, "label": base_rate["label"], "base": round(base, 2),
                      "per_sample": round(per_sample, 2), "samples": samples,
                      "subtotal": round(amount, 2), "assumptions": base_rate["assumptions"]})
    multiplier = COMPLEXITY[complexity]
    complexity_fee = subtotal * (multiplier - 1.0)
    expert_fee = hour_rate * extra_hours
    total = subtotal + complexity_fee + expert_fee
    assumptions = [
        "默认单价是可调整的示例费率，不是市场报价；用 --rates-json 或 --hour-rate 覆盖。",
        "样本数按样本表行数计；重复/技术重复也计为样本。",
        "复杂度系数：basic 0.8、standard 1.0、complex 1.5，作用于分析小计。",
        "额外专家工时按 --extra-hours × --hour-rate 单独计。",
        "不包含测序、湿实验、耗材、税费、差旅与未列出的分析类型。",
        "范围与排除项以《范围声明》为准；已验证/未验证内容见 docs/DISCLAIMER.md。",
    ]
    labor = {}
    total_hours = 0.0
    for name in analyses:
        cfg = LABOR_HOURS.get(name)
        if cfg:
            h = cfg["base_hours"] + cfg["per_sample_hours"] * samples
            labor[name] = round(h, 2)
            total_hours += h
    return {"samples": samples, "analyses": analyses, "complexity": complexity,
            "labor_hours": labor, "labor_hours_total": round(total_hours, 2),
            "complexity_multiplier": multiplier, "currency": currency,
            "items": items, "subtotal": round(subtotal, 2),
            "complexity_fee": round(complexity_fee, 2), "expert_hours": extra_hours,
            "hour_rate": hour_rate, "expert_fee": round(expert_fee, 2),
            "total": round(total, 2), "assumptions": assumptions}


def render_quote(quote: dict) -> str:
    lines = [
        "# 工时与报价估算", "",
        f"- 样本数：{quote['samples']}；分析类型：{', '.join(quote['analyses'])}；复杂度：{quote['complexity']}（×{quote['complexity_multiplier']}）",
        f"- 币种：{quote['currency']}", "",
        "| 分析 | 基础费 | 每样本 | 样本数 | 小计 |", "|---|---|---|---|---|",
    ]
    for item in quote["items"]:
        lines.append(f"| {item['analysis']}（{item['label']}） | {item['base']:.2f} | {item['per_sample']:.2f} | "
                     f"{item['samples']} | {item['subtotal']:.2f} |")
    lines += [
        "", f"- 分析小计：{quote['subtotal']:.2f} {quote['currency']}",
        f"- 复杂度调整：{quote['complexity_fee']:.2f} {quote['currency']}",
        f"- 额外专家工时：{quote['expert_hours']} h × {quote['hour_rate']:.2f} = {quote['expert_fee']:.2f} {quote['currency']}",
        f"- **合计：{quote['total']:.2f} {quote['currency']}**", "",
        "## 工时模型（人时估算，仅供参考）", "",
        *[f"- {k}：{v:.2f} h" for k, v in (quote.get("labor_hours") or {}).items()],
        f"- 合计：{quote.get('labor_hours_total', 0.0):.2f} h（未计入额外专家工时 {quote['expert_hours']} h）", "",
        "## 假设与可调项", "",
    ]
    lines += [f"- {item['analysis']}：{item['assumptions']}" for item in quote["items"]]
    lines += [f"- {a}" for a in quote["assumptions"]]
    return "\n".join(lines) + "\n"


def load_rates(path: str | Path) -> dict:
    path = Path(path)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError as exc:
        raise CommercialError(f"费率文件不存在：{path}", code="E_FILE_MISSING") from exc
    except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        raise CommercialError(f"费率文件不是合法 JSON：{exc}") from exc
    if not isinstance(data, dict):
        raise CommercialError("费率文件必须是 JSON 对象，如 {\"rnaseq\": {\"base\": 1500, \"per_sample\": 60}}")
    return data


# ---------- CLI handlers ----------
def cmd_templates(args) -> int:
    out = Path(args.out)
    if args.kind == "all":
        paths = write_templates(out, project=args.project or "<项目>", client=args.client or "<客户>")
    else:
        out.mkdir(parents=True, exist_ok=True)
        mapping = {
            "intake": ("01_intake_checklist.md", lambda: render_intake(args.project or "<项目>", args.client or "<客户>")),
            "scope": ("02_scope_statement.md", lambda: render_scope(args.project or "<项目>")),
            "manifest": ("03_delivery_manifest.md", lambda: render_manifest(args.project or "<项目>", args.package)),
            "change": ("04_change_log.md", lambda: render_change_log(args.project or "<项目>")),
            "destruction": ("05_data_destruction_record.md", lambda: render_destruction(args.project or "<项目>")),
        }
        if args.kind not in mapping:
            raise CommercialError(f"未知模板类型：{args.kind}")
        name, fn = mapping[args.kind]
        path = out / name
        path.write_text(fn(), encoding="utf-8")
        paths = [path]
    for path in paths:
        print(f"[templates] 已写出 {path}")
    return 0


def cmd_quote(args) -> int:
    rates = load_rates(args.rates_json) if args.rates_json else None
    quote = estimate_quote(args.samples, [a.strip() for a in args.analyses.split(",") if a.strip()],
                           complexity=args.complexity, hour_rate=args.hour_rate,
                           extra_hours=args.extra_hours, currency=args.currency, rates=rates)
    text = render_quote(quote)
    print(text, end="")
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        if out.suffix.lower() == ".json":
            out.write_text(json.dumps(quote, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        else:
            out.write_text(text, encoding="utf-8")
        print(f"[quote] 已写出 {out}")
    return 0
