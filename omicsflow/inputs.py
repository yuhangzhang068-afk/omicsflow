"""Input layer: ``design.yaml`` + samplesheet -> ``observations.tsv`` + ``contrasts.yaml``.

The samplesheet that nf-core/rnaseq consumes may hold one row per sequencing run, so the same
sample ID can appear several times (``WT_REP1`` in the Day-1 test data has two rows). The merged
count matrix has one column per sample, therefore observations are deduplicated by sample ID
here. A duplicate whose design columns disagree is an error, not a silent "first one wins".

``contrasts.yaml`` is written in the shape nf-core/differentialabundance expects, so the same
files can be handed to that pipeline later.
"""

from __future__ import annotations
from .errors import OmicsFlowError, Severity

import csv
import shutil
from dataclasses import dataclass, field
from pathlib import Path

import yaml


class InputError(OmicsFlowError, ValueError):
    """Raised when the samplesheet or the design does not allow a consistent design."""

    code = "E_INPUT"
    severity = Severity.NEEDS_HUMAN
    hint = "检查输入文件与 project.yaml；先运行 omicsflow validate --dir <项目目录> 看完整问题列表"


def design_formula(variable: str, covariates: list[str]) -> str:
    """The formula handed to the engine: covariates first, then the variable of interest.

    ``~ time + treatment`` — the order matters for the reader, not for the fit.
    """
    terms = [c for c in covariates if c != variable]
    return "~ " + " + ".join(terms + [variable])


@dataclass
class Contrast:
    id: str
    variable: str
    reference: str
    target: str

    def to_da(self, blocking: list[str] | None = None) -> dict:
        entry = {"id": self.id, "comparison": [self.variable, self.reference, self.target]}
        if blocking:
            entry["blocking_factors"] = list(blocking)
        return entry


@dataclass
class Design:
    project: str = "study"
    sample_id_column: str = "sample"
    group_column: str = "group"
    levels: list[str] = field(default_factory=list)
    batch_column: str | None = None
    covariates: list[str] = field(default_factory=list)
    contrasts: list[Contrast] = field(default_factory=list)

    @property
    def all_covariates(self) -> list[str]:
        """Batch column first, then the extra covariates, without duplicates."""
        columns = [self.batch_column] if self.batch_column else []
        columns += [c for c in self.covariates if c and c not in columns]
        return columns

    # -- serialisation -------------------------------------------------
    @classmethod
    def from_dict(cls, data: dict) -> "Design":
        contrasts = [
            Contrast(id=c["id"], variable=c.get("variable", data.get("group_column", "")),
                     reference=c["reference"], target=c["target"])
            for c in data.get("contrasts", [])
        ]
        raw_covariates = data.get("covariates") or []
        if isinstance(raw_covariates, str):
            raw_covariates = [raw_covariates]
        return cls(
            project=data.get("project", "study"),
            sample_id_column=data.get("sample_id_column", "sample"),
            group_column=data.get("group_column", "group"),
            levels=list(data.get("levels", [])),
            batch_column=data.get("batch_column") or None,
            covariates=[str(c) for c in raw_covariates if c],
            contrasts=contrasts,
        )

    @classmethod
    def from_yaml(cls, path: str | Path) -> "Design":
        data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
        design = cls.from_dict(data)
        design.validate()
        return design

    def to_dict(self) -> dict:
        return {
            "project": self.project,
            "sample_id_column": self.sample_id_column,
            "group_column": self.group_column,
            "levels": list(self.levels),
            "batch_column": self.batch_column,
            "covariates": list(self.covariates),
            "contrasts": [c.__dict__ for c in self.contrasts],
        }

    def write_yaml(self, path: str | Path) -> None:
        text = yaml.safe_dump(self.to_dict(), allow_unicode=True, sort_keys=False, default_flow_style=False)
        Path(path).write_text("# OmicsFlow 实验设计声明（由 omicsflow init 生成，可手工修改）\n" + text,
                              encoding="utf-8")

    # -- validation ----------------------------------------------------
    def validate(self, rows: list[dict] | None = None) -> None:
        """Structural checks, plus the covariate checks when the sample sheet is given."""
        if not self.group_column:
            raise InputError("design.yaml 缺少 group_column（分组列）")
        if not self.contrasts:
            raise InputError("design.yaml 缺少 contrasts（对比定义）")
        for contrast in self.contrasts:
            if contrast.variable != self.group_column:
                raise InputError(
                    f"对比 {contrast.id} 的 variable 是 {contrast.variable!r}，"
                    f"与 group_column {self.group_column!r} 不一致（本项目只支持按分组列做对比）"
                )
            if contrast.reference == contrast.target:
                raise InputError(f"对比 {contrast.id} 的 reference 与 target 相同")
            if self.levels:
                for level in (contrast.reference, contrast.target):
                    if level not in self.levels:
                        raise InputError(f"对比 {contrast.id} 用到的水平 {level!r} 不在 levels 里")
        if len(set(self.covariates)) != len(self.covariates):
            raise InputError(f"covariates 里有重复的列名：{', '.join(self.covariates)}")
        for column in self.all_covariates:
            if column == self.group_column:
                raise InputError(f"协变量 {column!r} 与分组列相同：协变量必须是分组列以外的列")
            if column == self.sample_id_column:
                raise InputError(f"协变量 {column!r} 是样本 ID 列，不能作为协变量")
        if rows is not None:
            self._validate_covariates(rows)

    def _validate_covariates(self, rows: list[dict]) -> None:
        """Covariates against the sample sheet: present, complete, not confounded with the group."""
        covariates = self.all_covariates
        if not covariates:
            return
        header = set(rows[0].keys())
        missing = [c for c in covariates if c not in header]
        if missing:
            raise InputError(
                f"样本表缺少协变量列：{', '.join(missing)}（现有列：{', '.join(sorted(header))}）"
            )
        for column in covariates:
            empty = [row.get(self.sample_id_column) or "?" for row in rows
                     if not (row.get(column) or "").strip()]
            if empty:
                raise InputError(
                    f"协变量 {column} 有 {len(empty)} 个缺失值（样本：{', '.join(empty[:5])}"
                    f"{' 等' if len(empty) > 5 else ''}）；协变量不能有缺失"
                )
            values = _distinct(rows, column)
            if len(values) < 2:
                raise InputError(
                    f"协变量 {column} 在样本表里只有 1 个取值（{values[0] if values else '空'}），无法纳入模型"
                )
            groups_by_value: dict[str, set[str]] = {}
            values_by_group: dict[str, set[str]] = {}
            for row in rows:
                value, group = row[column], row[self.group_column]
                groups_by_value.setdefault(value, set()).add(group)
                values_by_group.setdefault(group, set()).add(value)
            if all(len(groups) == 1 for groups in groups_by_value.values()):
                cross = "；".join(f"{value} → {'/'.join(sorted(groups))}"
                                  for value, groups in groups_by_value.items())
                raise InputError(
                    f"协变量 {column} 与分组列 {self.group_column} 完全混杂："
                    f"每个 {column} 水平只对应一个分组水平（{cross}）；"
                    f"请去掉这个协变量，或修正样本表"
                )
            if all(len(values_of_group) == 1 for values_of_group in values_by_group.values()):
                cross = "；".join(f"{group} → {'/'.join(sorted(values_of_group))}"
                                  for group, values_of_group in values_by_group.items())
                raise InputError(
                    f"协变量 {column} 与分组列 {self.group_column} 完全混杂："
                    f"每个分组水平只对应一个 {column} 水平（{cross}）；"
                    f"请去掉这个协变量，或修正样本表"
                )
        self._check_design_rank(rows)

    def _check_design_rank(self, rows: list[dict]) -> None:
        """A rank-deficient design matrix cannot be fitted; say so before the engine does."""
        import numpy as np
        import pandas as pd
        from formulaic import model_matrix

        columns = [self.group_column, *self.all_covariates]
        frame = pd.DataFrame([{column: row[column] for column in columns} for row in rows])
        formula = design_formula(self.group_column, self.all_covariates)
        matrix = np.asarray(model_matrix(formula, frame), dtype=float)
        rank = int(np.linalg.matrix_rank(matrix))
        if rank < matrix.shape[1]:
            raise InputError(
                f"设计公式 {formula} 的设计矩阵不满秩（秩 {rank} < {matrix.shape[1]} 列）："
                f"协变量之间或协变量与分组列之间存在完全共线，无法区分各自的效应；请去掉多余的协变量"
            )


# ----------------------------------------------------------------------
# tables
# ----------------------------------------------------------------------
def read_table(path: str | Path) -> list[dict]:
    """Read a CSV or TSV file into a list of dicts (header row required)."""
    path = Path(path)
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames:
            raise InputError(f"{path.name} 没有表头行")
        rows = [{(k or "").strip(): (v or "").strip() for k, v in row.items()} for row in reader]
    if not rows:
        raise InputError(f"{path.name} 没有数据行")
    return rows


def _require_columns(rows: list[dict], columns: list[str], source: str) -> None:
    header = set(rows[0].keys())
    missing = [c for c in columns if c not in header]
    if missing:
        raise InputError(f"{source} 缺少列：{', '.join(missing)}（现有列：{', '.join(sorted(header))}）")


def build_observations(design: Design, rows: list[dict], source: str = "samplesheet") -> tuple[list[dict], list[str]]:
    """Deduplicate ``rows`` by sample ID and keep only the design columns.

    Returns ``(observations, notes)``; ``notes`` are human-readable remarks (e.g. how many
    duplicate rows were merged).
    """
    wanted = [design.sample_id_column, design.group_column, *design.all_covariates]
    _require_columns(rows, wanted, source)
    design.validate(rows)

    by_sample: dict[str, dict] = {}
    notes: list[str] = []
    merged = 0
    for row in rows:
        sample = row[design.sample_id_column]
        if not sample:
            raise InputError(f"{source} 里有空的样本 ID")
        keep = {column: row[column] for column in wanted}
        if not keep[design.group_column]:
            raise InputError(f"样本 {sample} 的分组列 {design.group_column} 为空")
        if sample in by_sample:
            merged += 1
            if by_sample[sample] != keep:
                raise InputError(
                    f"样本 {sample} 出现多行，但设计列取值不一致："
                    f"{by_sample[sample]} vs {keep}；请先修正样本表"
                )
            continue
        by_sample[sample] = keep
    if merged:
        notes.append(f"按样本 ID 去重：合并掉 {merged} 行重复记录（{len(rows)} 行 → {len(by_sample)} 个样本）")

    observations = [dict(by_sample[s]) for s in by_sample]
    if design.levels:
        observed = {o[design.group_column] for o in observations}
        unknown = sorted(observed - set(design.levels))
        if unknown:
            raise InputError(
                f"样本表里的分组取值 {', '.join(unknown)} 不在 design.yaml 的 levels 里"
                f"（levels：{', '.join(design.levels)}）"
            )
    return observations, notes


def write_observations(observations: list[dict], design: Design, path: str | Path) -> None:
    columns = [design.sample_id_column, design.group_column, *design.all_covariates]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(observations)


def build_contrasts(design: Design) -> dict:
    blocking = design.all_covariates or None
    return {"contrasts": [c.to_da(blocking) for c in design.contrasts]}


def write_contrasts(design: Design, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    text = yaml.safe_dump(build_contrasts(design), allow_unicode=True, sort_keys=False,
                          default_flow_style=False)
    path.write_text("# OmicsFlow 对比定义（与 nf-core/differentialabundance 的 contrasts.yaml 同形）\n" + text,
                    encoding="utf-8")


def prepare_inputs(design: Design, samplesheet: str | Path, outdir: str | Path,
                   design_path: str | Path | None = None) -> dict:
    """Write ``observations.tsv`` and ``contrasts.yaml`` into ``outdir``; return a small summary.

    When ``design_path`` is given, ``design.yaml`` is copied next to them so that the directory
    is the complete input layer (the delivery layer expects all three files there).
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = read_table(samplesheet)
    observations, notes = build_observations(design, rows, source=Path(samplesheet).name)
    write_observations(observations, design, outdir / "observations.tsv")
    write_contrasts(design, outdir / "contrasts.yaml")
    if design_path:
        source = Path(design_path)
        if source.resolve() != (outdir / "design.yaml").resolve():
            shutil.copy2(source, outdir / "design.yaml")
    return {"samples": len(observations), "notes": notes,
            "observations": str(outdir / "observations.tsv"),
            "contrasts": str(outdir / "contrasts.yaml")}


# ----------------------------------------------------------------------
# omicsflow init
# ----------------------------------------------------------------------
def _distinct(rows: list[dict], column: str) -> list[str]:
    """Distinct values in order of first appearance."""
    seen: list[str] = []
    for row in rows:
        value = row.get(column, "")
        if value and value not in seen:
            seen.append(value)
    return seen


# Column names that look like a grouping factor. Only used to order the candidates offered by
# `omicsflow init`; the user can always pick another column.
FACTOR_HINTS = ("group", "condition", "treatment", "genotype", "phenotype", "disease", "status",
                "exposure", "dose", "time", "tissue", "cell", "sex", "age")
# Columns that are technical metadata, never a factor of interest.
TECHNICAL_COLUMNS = {"strandedness", "library_layout", "library_selection", "library_source",
                     "library_strategy", "instrument_model", "instrument_platform", "tax_id"}


def _candidate_columns(rows: list[dict], exclude: set[str], n_samples: int) -> list[str]:
    """Columns that look like grouping factors.

    A factor has 2..10 distinct values, no empty cell, and repeats across samples: a column
    with one distinct value per sample is an identifier (accession, read count, checksum), not
    a factor. Candidates whose name hints at a factor come first.
    """
    limit = min(10, max(2, n_samples - 1))
    candidates = []
    for column in rows[0].keys():
        if column in exclude or column in TECHNICAL_COLUMNS:
            continue
        values = [row.get(column, "") for row in rows]
        if any(not v for v in values):
            continue
        distinct = _distinct(rows, column)
        if 2 <= len(distinct) <= min(10, limit):
            candidates.append(column)
    hinted = [c for c in candidates if any(hint in c.lower() for hint in FACTOR_HINTS)]
    rest = [c for c in candidates if c not in hinted]
    return hinted + rest


def _ask(question: str, options: list[str], default: int, assume_yes: bool) -> int:
    """One multiple-choice question; returns the chosen index (0-based)."""
    if assume_yes or not options:
        return default
    print(f"\n{question}")
    for index, option in enumerate(options, 1):
        marker = "（默认）" if index - 1 == default else ""
        print(f"  [{index}] {option}{marker}")
    while True:
        answer = input(f"请选择 [1-{len(options)}]，直接回车用默认：").strip()
        if not answer:
            return default
        if answer.isdigit() and 1 <= int(answer) <= len(options):
            return int(answer) - 1
        print("输入无效，请输入列表里的编号。")


def _ask_text(question: str, default: str, assume_yes: bool) -> str:
    if assume_yes:
        return default
    answer = input(f"\n{question}（默认 {default}）：").strip()
    return answer or default


def cmd_prepare(args) -> int:
    """``omicsflow prepare``: turn design.yaml + samplesheet into the two engine inputs."""
    design = Design.from_yaml(args.design)
    summary = prepare_inputs(design, args.samplesheet, args.out, design_path=args.design)
    for note in summary["notes"]:
        print(f"[prepare] {note}")
    print(f"[prepare] {summary['samples']} 个样本 → {summary['observations']}")
    print(f"[prepare] {len(design.contrasts)} 个对比 → {summary['contrasts']}")
    return 0


def design_from_samplesheet(samplesheet: str | Path, assume_yes: bool = False) -> Design:
    """Ask the six questions of ``omicsflow init`` and return the resulting :class:`Design`."""
    rows = read_table(samplesheet)
    header = list(rows[0].keys())
    id_default = header.index("sample") if "sample" in header else 0
    id_index = _ask("1/6 样本 ID 列是哪一列？", header, id_default, assume_yes)
    id_column = header[id_index]

    n_samples = len({row[id_column] for row in rows})
    candidates = _candidate_columns(rows, exclude={id_column}, n_samples=n_samples)
    if not candidates:
        raise InputError(f"{Path(samplesheet).name} 里没有可用于分组的列（需要 2–10 个不同取值、且在样本间重复出现的列）")
    group_index = _ask("2/6 分组列是哪一列？", candidates, 0, assume_yes)
    group_column = candidates[group_index]

    levels = _distinct(rows, group_column)
    ref_index = _ask("3/6 参考水平（基线）是哪一个？其余水平都相对它比较", levels, 0, assume_yes)
    reference = levels[ref_index]

    batch_candidates = _candidate_columns(rows, exclude={id_column, group_column}, n_samples=n_samples)
    batch_options = ["（无批次/配对列）"] + batch_candidates
    batch_index = _ask("4/6 是否有批次或配对列需要纳入模型？", batch_options, 0, assume_yes)
    batch_column = None if batch_index == 0 else batch_candidates[batch_index - 1]

    targets = [level for level in levels if level != reference]
    target_index = _ask("5/6 要做哪些对比？", ["全部非参考水平 vs 参考水平"] + targets, 0, assume_yes)
    chosen = targets if target_index == 0 else [targets[target_index - 1]]
    contrasts = [
        Contrast(id=f"{group_column}_{reference}_{target}".replace(" ", "_"),
                 variable=group_column, reference=reference, target=target)
        for target in chosen
    ]

    project = _ask_text("6/6 项目名称", Path.cwd().name or "study", assume_yes)
    design = Design(project=project, sample_id_column=id_column, group_column=group_column,
                    levels=levels, batch_column=batch_column, contrasts=contrasts)
    design.validate()
    return design


def cmd_init(args) -> int:
    """Chinese multiple-choice wizard that writes ``design.yaml``."""
    assume_yes = bool(getattr(args, "yes", False))
    samplesheet = getattr(args, "samplesheet", None)
    out = Path(getattr(args, "out", "design.yaml"))

    if not samplesheet:
        design = Design(
            project=Path.cwd().name or "study",
            levels=["control", "treated"],
            contrasts=[Contrast(id="control_treated", variable="group", reference="control", target="treated")],
        )
        design.write_yaml(out)
        print(f"[init] 没有给样本表，已写出带默认值的 {out}；请按实际情况修改。")
        return 0

    design = design_from_samplesheet(samplesheet, assume_yes=assume_yes)
    design.write_yaml(out)

    print(f"\n[init] 已写出 {out}")
    print(f"       样本 ID 列：{design.sample_id_column}；分组列：{design.group_column}"
          f"（水平：{', '.join(design.levels)}）")
    first = design.contrasts[0]
    print(f"       参考水平：{first.reference}；批次列：{design.batch_column or '无'}")
    print("       如需纳入更多协变量（如时间点、性别），可在 design.yaml 里加一行 covariates: [列名, …]")
    for contrast in design.contrasts:
        print(f"       对比 {contrast.id}：{contrast.target} vs {contrast.reference}")
    return 0
