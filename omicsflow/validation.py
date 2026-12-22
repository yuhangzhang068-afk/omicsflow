"""Input validation layer (OP 1.3): check everything up front and report every problem.

``validate_project(dir)`` reads ``project.yaml`` plus the two input tables and returns a
:class:`ValidationReport` — a flat list of issues, each with a stable code, a severity
(``error`` = refuse to run, ``warning`` = run but record) and a Chinese message with a hint.
Nothing here raises for bad input: malformed files become issues, so one pass lists *all*
problems instead of stopping at the first exception.

The numeric/semantic checks in :mod:`omicsflow.inputs` (``Design.validate``) are reused and
their Chinese messages are mapped to codes here, so the two layers cannot drift apart.
"""

from __future__ import annotations

import csv
import math
from dataclasses import asdict, dataclass, field
from pathlib import Path

import yaml
from pydantic import ValidationError

from .inputs import InputError
from .project import PROJECT_FILE, Project, _format_validation_error

ERROR = "error"
WARNING = "warning"

# How many offending items to quote in one message.
SAMPLE_LIMIT = 5


@dataclass
class Issue:
    code: str
    severity: str
    message: str
    hint: str = ""
    where: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class ValidationReport:
    issues: list[Issue] = field(default_factory=list)

    def add(self, code: str, severity: str, message: str, hint: str = "", where: str = "") -> None:
        self.issues.append(Issue(code=code, severity=severity, message=message, hint=hint, where=where))

    def extend(self, report: "ValidationReport") -> None:
        self.issues.extend(report.issues)

    @property
    def errors(self) -> list[Issue]:
        return [i for i in self.issues if i.severity == ERROR]

    @property
    def warnings(self) -> list[Issue]:
        return [i for i in self.issues if i.severity == WARNING]

    @property
    def ok(self) -> bool:
        return not self.errors

    def to_dict(self) -> dict:
        return {
            "ok": self.ok,
            "errors": len(self.errors),
            "warnings": len(self.warnings),
            "issues": [issue.to_dict() for issue in self.issues],
        }


def _quote(items: list[str]) -> str:
    shown = ", ".join(items[:SAMPLE_LIMIT])
    return shown + (f" 等 {len(items)} 个" if len(items) > SAMPLE_LIMIT else "")


# ----------------------------------------------------------------------
# individual checks
# ----------------------------------------------------------------------
def _read_samplesheet(path: Path) -> tuple[list[str], list[dict] | None, str | None]:
    """Returns ``(header, rows, problem)``; ``problem`` is a (code, message) pair when unreadable."""
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
    try:
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            if not reader.fieldnames:
                return [], None, "header"
            header = [(name or "").strip() for name in reader.fieldnames]
            rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    except UnicodeDecodeError:
        return [], None, "encoding"
    return header, rows, None


def _check_parameters(project: Project, project_dir: Path, report: ValidationReport) -> None:
    alpha = project.differential.alpha
    if not (0.0 < alpha < 1.0):
        report.add("E_ALPHA_RANGE", ERROR,
                   f"differential.alpha = {alpha} 不在 (0, 1) 之间：它是 padj 的显著性阈值",
                   hint="常用值 0.05 或 0.1", where="project.yaml -> differential.alpha")

    spec = project.enrichment
    if spec.min_size < 1:
        report.add("E_ENRICH_MIN_SIZE", ERROR, f"enrichment.min_size = {spec.min_size} 必须 ≥ 1",
                   hint="常用 10", where="project.yaml -> enrichment.min_size")
    if spec.max_size <= spec.min_size:
        report.add("E_ENRICH_SIZE_ORDER", ERROR,
                   f"enrichment.min_size（{spec.min_size}）必须小于 max_size（{spec.max_size}）",
                   hint="常用 min_size 10、max_size 500", where="project.yaml -> enrichment.max_size")
    if spec.permutations < 10:
        report.add("E_ENRICH_PERMUTATIONS", ERROR,
                   f"enrichment.permutations = {spec.permutations} 太小（< 10），置换检验无法给出有意义的 p 值",
                   hint="常用 1000", where="project.yaml -> enrichment.permutations")
    elif spec.permutations < 100:
        report.add("W_ENRICH_FEW_PERMUTATIONS", WARNING,
                   f"enrichment.permutations = {spec.permutations} < 100：GSEA 的 p 值分辨率只有 1/{spec.permutations}",
                   hint="正式结果建议 1000", where="project.yaml -> enrichment.permutations")
    if not (0.0 < spec.fdr < 1.0):
        report.add("E_ENRICH_FDR_RANGE", ERROR, f"enrichment.fdr = {spec.fdr} 不在 (0, 1) 之间",
                   hint="常用 0.25（GSEA 默认）或 0.05", where="project.yaml -> enrichment.fdr")

    package = project.output.package
    package_path = Path(package)
    if package_path.is_absolute() or ".." in package_path.parts:
        report.add("E_OUTPUT_PATH", ERROR,
                   f"output.package = {package!r} 必须是项目目录内的相对路径（不能是绝对路径或含 ..）",
                   hint="例如 results 或 deliverables/run1", where="project.yaml -> output.package")

    if spec.gmt is not None:
        gmt = project_dir / spec.gmt
        if not gmt.is_file():
            report.add("E_GMT_MISSING", ERROR,
                       f"enrichment.gmt 指向的 GMT 文件不存在：{spec.gmt}",
                       hint="换成正确的相对路径，或改用 organism: mouse|human 用内置 Hallmark",
                       where="project.yaml -> enrichment.gmt")
        else:
            _check_gmt(gmt, report, spec.gmt)
    else:
        from .genesets import resolve_gene_set
        try:
            resolve_gene_set(str(spec.gene_set), str(spec.organism))
        except Exception as exc:  # missing/unreadable gene set file, fetch needed, ...
            hint = "检查 omicsflow/datasets/ 是否完整；go:bp 先运行 omicsflow genesets fetch go:bp --organism mouse|human"
            report.add("E_BUNDLED_GMT_MISSING", ERROR, f"基因集不可用：{exc}", hint=hint,
                       where="project.yaml -> enrichment.gene_set / enrichment.organism")


def _check_gmt(path: Path, report: ValidationReport, label: str) -> None:
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines:
        report.add("E_GMT_FORMAT", ERROR, f"GMT 文件 {label} 是空的",
                   hint="每行应为 基因集名<TAB>描述<TAB>基因1<TAB>基因2…", where=label)
        return
    bad = [str(index) for index, line in enumerate(lines, 1) if len(line.split("\t")) < 3]
    if bad:
        report.add("E_GMT_FORMAT", ERROR,
                   f"GMT 文件 {label} 有 {len(bad)} 行少于 3 列（行 {_quote(bad)}）",
                   hint="每行应为 基因集名<TAB>描述<TAB>基因1<TAB>基因2…", where=label)


def _classify_design_error(message: str) -> str:
    if "reference 与 target 相同" in message:
        return "E_CONTRAST_SAME_LEVEL"
    if "不在 levels 里" in message:
        return "E_CONTRAST_UNKNOWN_LEVEL"
    if "缺少 contrasts" in message:
        return "E_CONTRAST_MISSING"
    if "只支持按分组列做对比" in message:
        return "E_CONTRAST_VARIABLE"
    if "完全混杂" in message:
        return "E_DESIGN_CONFOUNDED"
    if "不满秩" in message:
        return "E_DESIGN_RANK"
    if "协变量" in message or "covariates" in message:
        return "E_COVARIATE"
    if "重复" in message and "对比" in message:
        return "E_CONTRAST_DUPLICATE_ID"
    return "E_DESIGN_INVALID"


def _check_samplesheet(project: Project, project_dir: Path, report: ValidationReport) -> list[dict] | None:
    """Samplesheet checks; returns the parsed rows when the table is usable."""
    path = project.samplesheet_path(project_dir)
    where = project.inputs.samplesheet
    if not path.is_file():
        report.add("E_SAMPLESHEET_MISSING", ERROR, f"找不到样本表：{where}",
                   hint="检查 project.yaml -> inputs.samplesheet 是否指向存在的文件", where=where)
        return None
    header, rows, problem = _read_samplesheet(path)
    if problem == "header":
        report.add("E_SAMPLESHEET_NO_HEADER", ERROR, f"样本表 {where} 没有表头行",
                   hint="第一行必须是列名，至少包含样本 ID 列与分组列", where=where)
        return None
    if problem == "encoding":
        report.add("E_SAMPLESHEET_ENCODING", ERROR, f"样本表 {where} 不是 UTF-8 文本",
                   hint="另存为 UTF-8（CSV 或 TSV）", where=where)
        return None
    if not rows:
        report.add("E_SAMPLESHEET_EMPTY", ERROR, f"样本表 {where} 只有表头，没有数据行",
                   hint="每个样本一行", where=where)
        return None

    design = project.to_design()
    wanted = [design.sample_id_column, design.group_column, *design.all_covariates]
    missing_columns = [column for column in wanted if column not in header]
    if missing_columns:
        report.add("E_SAMPLESHEET_COLUMN", ERROR,
                   f"样本表 {where} 缺少列：{_quote(missing_columns)}（现有列：{', '.join(header[:10])}…）",
                   hint="列名必须与 project.yaml -> design 里的 sample_id_column / group_column / covariates 一致",
                   where=where)
        return None

    id_col, group_col = design.sample_id_column, design.group_column
    by_sample: dict[str, dict] = {}
    conflicts: list[str] = []
    duplicates = 0
    for row in rows:
        sample = row.get(id_col, "")
        if not sample:
            report.add("E_SAMPLE_ID_EMPTY", ERROR, f"样本表 {where} 里有空的样本 ID（列 {id_col}）",
                       hint="每行都要填样本 ID", where=where)
            break
        if not row.get(group_col, ""):
            report.add("E_GROUP_EMPTY", ERROR,
                       f"样本 {sample} 的分组列 {group_col} 为空",
                       hint="每个样本都要有分组取值", where=where)
            continue
        keep = {column: row[column] for column in wanted}
        if sample in by_sample:
            duplicates += 1
            if by_sample[sample] != keep:
                conflicts.append(sample)
            continue
        by_sample[sample] = keep
    if conflicts:
        report.add("E_SAMPLE_DUPLICATE_CONFLICT", ERROR,
                   f"样本 ID 重复且设计列取值不一致：{_quote(conflicts)}",
                   hint="同一测序样本的多行记录，分组/协变量取值必须一致；不一致就是录错了，请先改样本表",
                   where=where)
    elif duplicates:
        report.add("W_SAMPLE_DUPLICATE_MERGED", WARNING,
                   f"样本表有 {duplicates} 行重复样本 ID（设计列取值一致），预处理时会合并",
                   hint="常见于一个样本多个测序 run，可接受", where=where)

    observations = list(by_sample.values())
    if design.levels:
        observed = sorted({o[group_col] for o in observations})
        unknown = [level for level in observed if level not in design.levels]
        if unknown:
            report.add("E_GROUP_LEVEL_UNKNOWN", ERROR,
                       f"样本表里的分组取值 {_quote(unknown)} 不在 design.levels（{', '.join(design.levels)}）里",
                       hint="改样本表，或在 project.yaml -> design.levels 里补上这些水平",
                       where=where)

    # group sizes: 1 sample = refuse, 2 samples = warn
    counts: dict[str, int] = {}
    for observation in observations:
        counts[observation[group_col]] = counts.get(observation[group_col], 0) + 1
    single = [level for level, n in counts.items() if n == 1]
    pair = [level for level, n in counts.items() if n == 2]
    if single:
        report.add("E_REPLICATE_ONE", ERROR,
                   f"分组水平 {_quote(single)} 只有 1 个样本：没有组内重复，无法估计变异，差异分析不可用",
                   hint="每个要比较的水平至少 2 个生物学重复", where=where)
    if pair:
        report.add("W_LOW_REPLICATE", WARNING,
                   f"分组水平 {_quote(pair)} 只有 2 个样本：可以跑，但统计功效与离散度估计都不稳",
                   hint="条件允许时每水平 ≥ 3 个重复", where=where)

    # contrasts: levels that appear in a contrast must exist in the samplesheet
    for contrast in design.contrasts:
        empty = [level for level in (contrast.reference, contrast.target) if counts.get(level, 0) == 0]
        if empty:
            report.add("E_CONTRAST_EMPTY_LEVEL", ERROR,
                       f"对比 {contrast.id} 用到的水平 {_quote(empty)} 在样本表里没有样本",
                       hint="检查 design.levels / contrasts 与样本表的取值", where="project.yaml -> design.contrasts")
    # contrast ids must be unique (file names use them)
    seen: set[str] = set()
    for contrast in design.contrasts:
        if contrast.id in seen:
            report.add("E_CONTRAST_DUPLICATE_ID", ERROR,
                       f"对比 id {contrast.id!r} 重复：结果文件名会互相覆盖",
                       hint="每个对比的 id 必须唯一", where="project.yaml -> design.contrasts")
        seen.add(contrast.id)

    # structural + covariate + rank checks from the input layer (shared messages)
    try:
        design.validate(rows)
    except InputError as exc:
        report.add(_classify_design_error(str(exc)), ERROR, str(exc),
                   hint="按消息修正 project.yaml 的 design 段或样本表", where="project.yaml -> design")
    return rows


def _check_counts(project: Project, project_dir: Path, sample_ids: list[str] | None,
                  report: ValidationReport) -> None:
    path = project.counts_path(project_dir)
    where = project.inputs.counts
    if not path.is_file():
        report.add("E_COUNTS_MISSING", ERROR, f"找不到计数矩阵：{where}",
                   hint="检查 project.yaml -> inputs.counts 是否指向存在的文件", where=where)
        return
    try:
        handle = path.open(newline="", encoding="utf-8-sig")
    except OSError as exc:
        report.add("E_COUNTS_UNREADABLE", ERROR, f"无法读取计数矩阵 {where}：{exc}", where=where)
        return
    with handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header is None:
            report.add("E_COUNTS_EMPTY", ERROR, f"计数矩阵 {where} 是空文件", where=where)
            return
        header = [column.strip() for column in header]
        if len(header) < 3:
            report.add("E_COUNTS_SHAPE", ERROR,
                       f"计数矩阵 {where} 只有 {len(header)} 列：至少需要基因 ID 列、基因名列和 2 个样本列",
                       hint="第一列 gene_id、第二列 gene_name、其后每个样本一列", where=where)
            return
        id_column = "gene_id" if "gene_id" in header else header[0]
        id_index = header.index(id_column)
        name_index = header.index("gene_name") if "gene_name" in header else None
        sample_columns = [c for i, c in enumerate(header) if i != id_index and i != name_index]
        if len(sample_columns) < 2:
            report.add("E_COUNTS_SHAPE", ERROR,
                       f"计数矩阵 {where} 只有 {len(sample_columns)} 个样本列：至少需要 2 个样本",
                       hint="每个样本一列，列名是样本 ID", where=where)
            return

        seen: set[str] = set()
        duplicate_ids: list[str] = []
        empty_ids = 0
        non_numeric: list[str] = []
        missing_values: list[str] = []
        negative: list[str] = []
        non_integer = 0
        all_zero_rows = 0
        n_rows = 0
        for line_no, row in enumerate(reader, 2):
            if not row or not any(cell.strip() for cell in row):
                continue
            n_rows += 1
            gene = row[id_index].strip() if len(row) > id_index else ""
            if not gene:
                empty_ids += 1
            elif gene in seen:
                if gene not in duplicate_ids:
                    duplicate_ids.append(gene)
            else:
                seen.add(gene)
            if len(row) < len(header):
                missing_values.append(f"{gene or line_no}")
                continue
            row_has_signal = False
            for index in range(len(header)):
                if index == id_index or index == name_index:
                    continue
                value = row[index].strip()
                label = f"{gene or line_no}@{header[index]}"
                if value == "" or value.lower() in {"na", "nan", "null"}:
                    missing_values.append(label)
                    continue
                try:
                    number = float(value)
                except ValueError:
                    non_numeric.append(f"{label}={value[:12]}")
                    continue
                if math.isnan(number) or math.isinf(number):
                    missing_values.append(label)
                    continue
                if number < 0:
                    negative.append(f"{label}={value[:12]}")
                    continue
                if number != int(number):
                    non_integer += 1
                if number > 0:
                    row_has_signal = True
            if not row_has_signal:
                all_zero_rows += 1

        if n_rows == 0:
            report.add("E_COUNTS_EMPTY", ERROR, f"计数矩阵 {where} 只有表头，没有基因行", where=where)
            return
        if empty_ids:
            report.add("E_GENE_ID_EMPTY", ERROR,
                       f"计数矩阵 {where} 有 {empty_ids} 行基因 ID 为空",
                       hint="每行第一列（gene_id）必须有值", where=where)
        if duplicate_ids:
            report.add("E_GENE_ID_DUPLICATE", ERROR,
                       f"计数矩阵 {where} 有 {len(duplicate_ids)} 个重复的基因 ID：{_quote(duplicate_ids)}",
                       hint="基因 ID 必须唯一；请先合并/改名重复行", where=where)
        if non_numeric:
            report.add("E_COUNTS_NON_NUMERIC", ERROR,
                       f"计数矩阵 {where} 有 {len(non_numeric)} 个非数值单元：{_quote(non_numeric)}",
                       hint="计数必须是数字；字符值不能进入差异分析", where=where)
        if missing_values:
            report.add("E_COUNTS_MISSING_VALUE", ERROR,
                       f"计数矩阵 {where} 有 {len(missing_values)} 个缺失值（空/NaN/NA/列数不足）：{_quote(missing_values)}",
                       hint="补齐整数计数（缺失不能当 0 处理）", where=where)
        if negative:
            report.add("E_COUNTS_NEGATIVE", ERROR,
                       f"计数矩阵 {where} 有 {len(negative)} 个负值：{_quote(negative)}",
                       hint="计数矩阵不应有负数（log 变换后的矩阵不能直接当 counts 用）", where=where)
        if non_integer:
            report.add("W_COUNTS_NON_INTEGER", WARNING,
                       f"计数矩阵 {where} 有 {non_integer} 个非整数单元：差异分析前会四舍五入",
                       hint="tximport/featureCounts 的原始计数应为整数；确认这不是 TPM/FPKM", where=where)
        if all_zero_rows:
            report.add("W_ALL_ZERO_GENES", WARNING,
                       f"计数矩阵 {where} 有 {all_zero_rows} 个基因在所有样本里都是 0",
                       hint="不影响运行，但基因数统计会包含它们", where=where)

        if sample_ids is not None:
            counts_set = set(sample_columns)
            sample_set = set(sample_ids)
            missing = sorted(sample_set - counts_set)
            extra = sorted(counts_set - sample_set)
            if missing:
                report.add("E_SAMPLE_NOT_IN_COUNTS", ERROR,
                           f"样本表里的 {len(missing)} 个样本在计数矩阵里没有列：{_quote(missing)}",
                           hint="样本表与计数矩阵的样本 ID 必须一一对应（拼写/大小写/前后缀）", where=where)
            if extra:
                report.add("W_EXTRA_SAMPLE_COLUMN", WARNING,
                           f"计数矩阵里有 {len(extra)} 个样本列不在样本表里：{_quote(extra)}",
                           hint="这些列不会进入分析；确认是否多余或样本表漏了样本", where=where)


# ----------------------------------------------------------------------
# entry points
# ----------------------------------------------------------------------
def validate_project(project_dir: str | Path) -> ValidationReport:
    """Run every check on a project directory; never raises for bad input."""
    project_dir = Path(project_dir)
    report = ValidationReport()
    yaml_path = project_dir / PROJECT_FILE if project_dir.is_dir() else project_dir
    if not yaml_path.is_file():
        report.add("E_PROJECT_YAML", ERROR, f"找不到 project.yaml：{yaml_path}",
                   hint="先运行 omicsflow project init --dir <项目目录> …", where=str(yaml_path))
        return report
    try:
        data = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:
        report.add("E_PROJECT_YAML", ERROR, f"project.yaml 不是合法的 YAML：{exc}",
                   hint="检查缩进与冒号", where="project.yaml")
        return report
    if not isinstance(data, dict):
        report.add("E_PROJECT_YAML", ERROR,
                   f"project.yaml 顶层必须是映射（键: 值），现在读到的是 {type(data).__name__}",
                   hint="按 omicsflow project init 生成的文件改", where="project.yaml")
        return report
    try:
        project = Project.model_validate(data)
    except ValidationError as exc:
        report.add("E_PROJECT_FIELD", ERROR, "project.yaml 字段错误：" + _format_validation_error(exc),
                   hint="按消息里的字段位置修改 project.yaml", where="project.yaml")
        return report

    _check_parameters(project, project_dir, report)
    rows = _check_samplesheet(project, project_dir, report)
    sample_ids = None
    if rows is not None:
        id_col = project.design.sample_id_column
        sample_ids = list(dict.fromkeys(row.get(id_col, "") for row in rows if row.get(id_col, "")))
    _check_counts(project, project_dir, sample_ids, report)
    return report


def format_report(report: ValidationReport, title: str = "") -> str:
    """Human-readable listing for the terminal."""
    lines: list[str] = []
    head = f"[validate] {title}：" if title else "[validate] "
    if not report.issues:
        return head + "通过，未发现问题。"
    lines.append(f"{head}{len(report.errors)} 个错误，{len(report.warnings)} 条警告")
    for issue in report.issues:
        label = "错误" if issue.severity == ERROR else "警告"
        location = f"（{issue.where}）" if issue.where else ""
        lines.append(f"  [{label}] [{issue.code}] {issue.message}{location}")
        if issue.hint:
            lines.append(f"          建议：{issue.hint}")
    lines.append("结论：" + ("通过（有警告，可以运行，警告会记入运行清单）" if report.ok
                            else "不通过（先修正上面的错误，再运行 omicsflow project run）"))
    return "\n".join(lines)


def cmd_validate(args) -> int:
    """``omicsflow validate`` / ``omicsflow project validate``: print the issue list."""
    directory = Path(args.dir)
    report = validate_project(directory)
    print(format_report(report, title=str(directory)))
    return 0 if report.ok else 3


def cmd_project_validate(args) -> int:
    return cmd_validate(args)