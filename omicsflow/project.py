"""Standard project model: ``project.yaml`` -> ``work/`` -> ``results/`` + ``run_manifest.json``.

Step 1.1 of the commercial track. A project is a directory with one parameter file
(``project.yaml``) that lists every knob (inputs, design, differential test, enrichment, output
directory, reproducibility), and a small fixed layout:

    <project>/
      project.yaml        全部参数（schema omicsflow.project/1）
      inputs/             计数矩阵与样本表（init 时复制进来；project.yaml 写相对路径）
      work/               中间产物：inputs/ differential/ enrichment/
      results/            交付包（与 ``omicsflow deliver`` 的编号目录同构）
      run_manifest.json   运行清单：版本、参数、输入/输出哈希、时间、环境
      logs/run.jsonl      结构化运行日志（1.4 起）
      .stages/<stage>.json 阶段断点记录（1.4 起）

Reproducible mode (``project.yaml`` 的 ``reproducible: true``，默认): every timestamp and
timing field that OmicsFlow itself writes is pinned to the project's ``created``/0.0, so two
runs of the same project with the same inputs produce byte-identical ``work/`` and
``results/`` trees. The one third-party field normalised is crosscheck's own
``verify_report.json -> receipt.generated`` (recorded in the manifest's ``normalisations``).
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import os
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator, model_validator

from . import __version__
from .claims_pack import build_pack
from .crosscheck import CrosscheckError, find_crosscheck, tool_version, write_run_record
from .crosscheck import run as run_crosscheck
from .deliver import deliver
from .engine_pydeseq2 import run_differential
from .errors import OmicsFlowError
from .enrichment import bundled_gene_set, run_enrichment
from .genesets import resolve_gene_set
from .environment import environment_info
from .inputs import Contrast, Design, InputError, design_from_samplesheet, prepare_inputs
from .report import render_report

SCHEMA = "omicsflow.project/1"
MANIFEST_SCHEMA = "omicsflow.manifest/1"
MANIFEST_NAME = "run_manifest.json"
PROJECT_FILE = "project.yaml"
STAGE_DIR = ".stages"
WORK_DIR = "work"
STAGES = ("prepare", "differential", "enrichment", "package")

NORMALISATIONS = [
    "reproducible 模式下 crosscheck 写入的 0.SupFile/crosscheck_pack/verify_report.json -> "
    "receipt.generated 规范化为 project.created 对应的 UTC 时间（ISO 8601，秒精度）",
    "reproducible 模式下 verify_report.json -> receipt.replay 的打包路径改写为相对交付包根目录的 "
    "0.SupFile/crosscheck_pack（去掉机器相关的绝对路径）",
    "reproducible 模式下 engine.json / enrichment.json / crosscheck_run.json 的耗时字段写 0.0，"
    "deliver 的 created/refreshed 与 crosscheck_run.json 的 recorded 写 project.created",
    "交付层与报告里的目录（输入层/引擎输出/富集输出/交付包）一律写相对项目根目录的路径"
    "（work/inputs、work/differential、work/enrichment、results），不含机器绝对路径",
]


# ----------------------------------------------------------------------
# schema
# ----------------------------------------------------------------------
class _Model(BaseModel):
    # extra="forbid" so that a typo in project.yaml is an error, not a silently ignored knob.
    model_config = ConfigDict(extra="forbid")


class InputsSpec(_Model):
    counts: str = Field(min_length=1, description="计数矩阵 TSV，相对项目目录")
    samplesheet: str = Field(min_length=1, description="样本表 CSV/TSV，相对项目目录")


class ContrastSpec(_Model):
    id: str = Field(min_length=1)
    variable: str | None = None
    reference: str = Field(min_length=1)
    target: str = Field(min_length=1)


class DesignSpec(_Model):
    sample_id_column: str = "sample"
    group_column: str = "group"
    levels: list[str] = Field(default_factory=list)
    batch_column: str | None = None
    covariates: list[str] = Field(default_factory=list)
    contrasts: list[ContrastSpec] = Field(default_factory=list)


class DifferentialSpec(_Model):
    engine: Literal["pydeseq2"] = "pydeseq2"
    alpha: float = 0.1


class EnrichmentSpec(_Model):
    organism: Literal["mouse", "human"] | None = "mouse"
    gmt: str | None = None
    gene_set: Literal["hallmark", "go:cc", "go:mf", "go:bp", "kegg"] = "hallmark"
    min_size: int = 10
    max_size: int = 500
    permutations: int = 1000
    seed: int = 123
    fdr: float = 0.25

    @model_validator(mode="after")
    def _one_gene_set(self) -> "EnrichmentSpec":
        if self.organism is not None and self.gmt is not None:
            raise ValueError("organism 与 gmt 只能填一个：organism + gene_set 用登记基因集（默认 hallmark），gmt 用你自己的 GMT 文件")
        if self.gene_set != "hallmark" and self.gmt is not None:
            raise ValueError("gene_set 与 gmt 只能填一个：gene_set 用登记基因集，gmt 用你自己的 GMT 文件")
        if self.organism is None and self.gmt is None:
            raise ValueError("organism 与 gmt 必须填一个（organism: mouse|human，或 gmt: 相对路径）")
        if self.gene_set == "kegg":
            raise ValueError("KEGG 基因集受许可限制，不内置、不自动下载：请把 gmt 指向你有权使用的本地 GMT 文件（organism 置 null）")
        return self


class OutputSpec(_Model):
    package: str = "results"


class Project(_Model):
    schema_version: Literal["omicsflow.project/1"] = Field(default=SCHEMA, alias="schema")
    project: str = Field(min_length=1)
    created: str = Field(default="", description="项目创建时间，可复现模式下用作全部输出时间戳")
    inputs: InputsSpec
    design: DesignSpec
    differential: DifferentialSpec = Field(default_factory=DifferentialSpec)
    enrichment: EnrichmentSpec = Field(default_factory=EnrichmentSpec)
    output: OutputSpec = Field(default_factory=OutputSpec)
    reproducible: bool = True
    theme_palette: Literal["default", "npg", "lancet", "jama"] | None = None
    gene_sets: list[str] | None = None

    @field_validator("created")
    @classmethod
    def _created_format(cls, value: str) -> str:
        if value:
            parsed(value)
        return value

    # -- helpers -------------------------------------------------------
    def to_design(self) -> Design:
        return Design(
            project=self.project,
            sample_id_column=self.design.sample_id_column,
            group_column=self.design.group_column,
            levels=list(self.design.levels),
            batch_column=self.design.batch_column,
            covariates=list(self.design.covariates),
            contrasts=[
                Contrast(id=c.id, variable=c.variable or self.design.group_column,
                         reference=c.reference, target=c.target)
                for c in self.design.contrasts
            ],
        )

    def counts_path(self, project_dir: str | Path) -> Path:
        return Path(project_dir) / self.inputs.counts

    def samplesheet_path(self, project_dir: str | Path) -> Path:
        return Path(project_dir) / self.inputs.samplesheet

    def results_path(self, project_dir: str | Path) -> Path:
        return Path(project_dir) / self.output.package

    def validate_design(self) -> None:
        """Structural design validation with the same messages as ``design.yaml``."""
        self.to_design().validate()

    # -- io ------------------------------------------------------------
    def to_dict(self) -> dict:
        return self.model_dump(by_alias=True, mode="json")

    def write_yaml(self, path: str | Path) -> None:
        path = Path(path)
        text = yaml.safe_dump(self.to_dict(), allow_unicode=True, sort_keys=False,
                              default_flow_style=False)
        path.write_text(
            "# OmicsFlow 项目参数（schema omicsflow.project/1；由 omicsflow project init 生成，可手工修改）\n"
            "# 改完先用 omicsflow project validate --dir <项目目录> 检查\n" + text,
            encoding="utf-8",
        )

    @classmethod
    def from_dict(cls, data: dict) -> "Project":
        try:
            project = cls.model_validate(data)
        except ValidationError as exc:
            raise InputError("project.yaml 字段错误：" + _format_validation_error(exc)) from exc
        project.validate_design()
        return project

    @classmethod
    def load(cls, project_dir: str | Path) -> "Project":
        path = Path(project_dir)
        if path.is_dir():
            path = path / PROJECT_FILE
        if not path.is_file():
            raise InputError(f"找不到 {PROJECT_FILE}：{path}（先运行 omicsflow project init）")
        try:
            data = yaml.safe_load(path.read_text(encoding="utf-8"))
        except yaml.YAMLError as exc:
            raise InputError(f"{path.name} 不是合法的 YAML：{exc}") from exc
        if not isinstance(data, dict):
            raise InputError(f"{path.name} 顶层必须是映射（键: 值），现在读到的是 {type(data).__name__}")
        return cls.from_dict(data)


def parsed(created: str) -> datetime:
    """Parse ``%Y-%m-%d %H:%M:%S %z``; raise ValueError with a readable message."""
    try:
        return datetime.strptime(created, "%Y-%m-%d %H:%M:%S %z")
    except ValueError as exc:
        raise ValueError("created 必须形如 '2026-12-16 12:00:00 +0800'（%Y-%m-%d %H:%M:%S %z）") from exc


def utc_iso(created: str) -> str:
    """``created`` -> crosscheck's ``receipt.generated`` shape (UTC, ``YYYY-MM-DDTHH:MM:SSZ``)."""
    return parsed(created).astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _format_validation_error(exc: ValidationError) -> str:
    parts = []
    for error in exc.errors():
        location = ".".join(str(item) for item in error.get("loc", ())) or "(顶层)"
        message = str(error.get("msg", "")).removeprefix("Value error, ")
        parts.append(f"{location}: {message}")
    return "；".join(parts)


def now_stamp() -> str:
    return time.strftime("%Y-%m-%d %H:%M:%S %z")


# ----------------------------------------------------------------------
# init
# ----------------------------------------------------------------------
def init_project(directory: str | Path, *, name: str | None = None, counts: str | Path,
                 samplesheet: str | Path, design: Design | None = None, assume_yes: bool = False,
                 enrichment: EnrichmentSpec | None = None, created: str | None = None,
                 reproducible: bool = True, palette: str | None = None,
                 gene_sets: list[str] | None = None) -> Project:
    """Create the standard project layout and write ``project.yaml``."""
    directory = Path(directory)
    counts, samplesheet = Path(counts), Path(samplesheet)
    for label, path in (("计数矩阵", counts), ("样本表", samplesheet)):
        if not path.is_file():
            raise InputError(f"找不到{label}：{path}")
    if (directory / PROJECT_FILE).exists():
        raise InputError(f"{directory / PROJECT_FILE} 已存在；要重建请换一个目录，或先手工删除它")
    inputs_dir = directory / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)

    copied = []
    for source in (counts, samplesheet):
        target = inputs_dir / source.name
        if source.resolve() != target.resolve():
            shutil.copy2(source, target)
            copied.append(source.name)

    if design is None:
        design = design_from_samplesheet(inputs_dir / samplesheet.name, assume_yes=assume_yes)
    design.project = name or design.project or directory.name
    design.validate()

    project = Project(
        project=name or design.project,
        created=created or now_stamp(),
        inputs=InputsSpec(counts=f"inputs/{counts.name}", samplesheet=f"inputs/{samplesheet.name}"),
        design=DesignSpec(
            sample_id_column=design.sample_id_column,
            group_column=design.group_column,
            levels=list(design.levels),
            batch_column=design.batch_column,
            covariates=list(design.covariates),
            contrasts=[
                ContrastSpec(id=c.id, variable=c.variable, reference=c.reference, target=c.target)
                for c in design.contrasts
            ],
        ),
        enrichment=enrichment or EnrichmentSpec(),
        reproducible=reproducible,
        theme_palette=palette if palette and palette != "default" else None,
        gene_sets=list(gene_sets) if gene_sets else None,
    )
    project.write_yaml(directory / PROJECT_FILE)
    return project


# ----------------------------------------------------------------------
# hashing helpers
# ----------------------------------------------------------------------
def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def tree_hashes(root: str | Path) -> dict[str, dict]:
    """Every regular file under ``root`` (sorted, POSIX relative paths) -> sha256/bytes."""
    root = Path(root)
    result: dict[str, dict] = {}
    if not root.is_dir():
        return result
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        relative = path.relative_to(root).as_posix()
        result[relative] = {"sha256": sha256_file(path), "bytes": path.stat().st_size}
    return result


# ----------------------------------------------------------------------
# stages
# ----------------------------------------------------------------------
def _swap_dir(target: Path, builder) -> None:
    """Build a stage output in ``<target>.tmp`` and swap it in with renames.

    If the builder raises, the previous ``target`` is left untouched and the temp dir is
    removed; a reader never sees a half-written stage directory. The builder may return a
    callable, which is then run with the final ``target`` path after the swap (used by the
    package stage to render the report on the final, non-temp path).
    """
    tmp = target.with_name(target.name + ".tmp")
    old = target.with_name(target.name + ".old")
    for leftover in (tmp, old):
        if leftover.exists():
            shutil.rmtree(leftover)
    tmp.mkdir(parents=True)
    try:
        after = builder(tmp)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    if target.exists():
        target.rename(old)
    tmp.rename(target)
    if old.exists():
        shutil.rmtree(old)
    if callable(after):
        after(target)


@contextlib.contextmanager
def _chdir(path: str | Path):
    previous = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def _prepare_stage(project: Project, project_dir: Path, out: Path) -> None:
    from .qc import run_qc

    design = project.to_design()
    design.write_yaml(out / "design.yaml")
    shutil.copy2(project.samplesheet_path(project_dir), out / "samplesheet.csv")
    prepare_inputs(design, out / "samplesheet.csv", out)
    run_qc(project.counts_path(project_dir), out / "observations.tsv", out / "qc.json",
           sample_column=design.sample_id_column, group_column=design.group_column,
           species=project.enrichment.organism, covariates=design.all_covariates)


def _differential_stage(project: Project, project_dir: Path, work: Path, out: Path) -> dict:
    return run_differential(
        project.counts_path(project_dir),
        work / "inputs" / "observations.tsv",
        work / "inputs" / "contrasts.yaml",
        out,
        alpha=project.differential.alpha,
        reproducible=project.reproducible,
    )


def _enrichment_gmt(project: Project, project_dir: Path) -> tuple[Path, dict | None]:
    """Resolve the configured gene set to a verified local GMT plus its version metadata."""
    spec = project.enrichment
    if spec.organism is not None:
        resolved = resolve_gene_set(spec.gene_set, spec.organism)
        return resolved["path"], resolved["metadata"]
    return project_dir / str(spec.gmt), None


def _enrichment_stage(project: Project, project_dir: Path, work: Path, out: Path) -> dict:
    spec = project.enrichment
    gmt, metadata = _enrichment_gmt(project, project_dir)
    return run_enrichment(
        work / "differential", gmt, out,
        min_size=spec.min_size, max_size=spec.max_size, permutation_num=spec.permutations,
        seed=spec.seed, fdr=spec.fdr, organism=spec.organism, reproducible=project.reproducible,
        gene_set_metadata=metadata,
    )


PACK_RELATIVE = "0.SupFile/crosscheck_pack"


def _normalise_crosscheck_receipt(package: Path, created: str) -> None:
    """Pin crosscheck's own receipt so reruns agree byte for byte.

    Two fields of ``verify_report.json -> receipt`` depend on where and when the pack lived:
    ``generated`` (wall clock) and ``replay`` (absolute path into the temp build directory).
    Both are rewritten to deterministic values in reproducible mode; the manifest lists this.
    """
    path = Path(package) / PACK_RELATIVE / "verify_report.json"
    if not path.is_file():
        return
    data = json.loads(path.read_text(encoding="utf-8"))
    receipt = data.get("receipt")
    if isinstance(receipt, dict):
        receipt["generated"] = utc_iso(created)
        receipt["replay"] = f"python3 -m crosscheck verify {PACK_RELATIVE}"
        with path.open("w", encoding="utf-8", newline="\n") as handle:
            json.dump(data, handle, ensure_ascii=False, indent=2)
            handle.write("\n")


def _deep_eligible(project: Project, project_dir: Path) -> bool:
    """Deep families are for transcriptome-scale matrices; small test fixtures skip them."""
    mode = os.environ.get("OMICSFLOW_DEEP", "auto").strip().lower()
    if mode in ("off", "0", "false", "no"):
        return False
    if mode in ("on", "1", "true", "yes"):
        return True
    try:
        path = project.counts_path(project_dir)
        with path.open(encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
            n_genes = sum(1 for _ in handle)
        n_samples = len([c for c in header if c not in ("Geneid", "gene_name", "gene_id")])
    except OSError:
        return False
    return n_genes >= 5000 and n_samples >= 6


def _package_stage(project: Project, project_dir: Path, tmp: Path):
    """Build the delivery package in ``tmp`` (relative to the project dir) and return the
    post-swap callback that renders the report at the final ``results/`` path.

    Everything runs with the project directory as working directory and relative paths, so
    the package records ``work/inputs`` etc. and does not leak machine paths.
    """
    fixed = project.created if project.reproducible else None
    tmp_rel = Path(os.path.relpath(Path(tmp).resolve(), Path(project_dir).resolve()))
    results_rel = Path(project.output.package)
    run_deep = _deep_eligible(project, project_dir)
    with _chdir(project_dir):
        deliver(tmp_rel, differential=Path(WORK_DIR) / "differential",
                enrichment=Path(WORK_DIR) / "enrichment", inputs=Path(WORK_DIR) / "inputs",
                project=project.project, created=fixed)
        if run_deep:
            from .rnaseq_deep import key_findings, run_deep_rnaseq
            deep_manifest = run_deep_rnaseq(tmp_rel, project, Path("."), work_dir=Path(WORK_DIR))
            key_findings(tmp_rel, deep_manifest)
        pack = build_pack(tmp_rel)
        root = find_crosscheck()
        record = {"claims": pack["claims"], "sentences": pack["sentences"]}
        if root is None:
            record.update({"ran": False,
                           "reason": "未检测到 crosscheck（环境变量 CROSSCHECK_DIR 或 .cache/vendor/agent-crosscheck）"})
            write_run_record(tmp_rel, record, recorded=fixed)
        else:
            try:
                result = run_crosscheck(pack["pack"], root, reproducible=project.reproducible)
            except CrosscheckError as exc:
                record.update({"ran": False, "reason": f"crosscheck 运行失败：{exc}"})
                write_run_record(tmp_rel, record, recorded=fixed)
            else:
                record.update({"ran": True, **result})
                write_run_record(tmp_rel, record, recorded=fixed)
                if project.reproducible:
                    _normalise_crosscheck_receipt(tmp_rel, project.created)

    def after_swap(_final: Path) -> None:
        with _chdir(project_dir):
            render_report(results_rel, timestamp=fixed)

    return after_swap


# ----------------------------------------------------------------------
# run: fingerprints, checkpoints, resume, structured log
# ----------------------------------------------------------------------
def _fingerprint(payload: dict) -> str:
    text = json.dumps(payload, sort_keys=True, ensure_ascii=False, default=str)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _tree_digest(directory: Path) -> str:
    return _fingerprint(tree_hashes(directory))


def checkpoint_path(project_dir: str | Path, stage: str) -> Path:
    return Path(project_dir) / STAGE_DIR / f"{stage}.json"


def read_checkpoint(project_dir: str | Path, stage: str) -> dict | None:
    path = checkpoint_path(project_dir, stage)
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None


def _write_checkpoint(project_dir: Path, stage: str, payload: dict) -> None:
    path = checkpoint_path(project_dir, stage)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def stage_target(project: Project, project_dir: Path, stage: str) -> Path:
    if stage == "package":
        return project.results_path(project_dir)
    return project_dir / WORK_DIR / ("inputs" if stage == "prepare" else stage)


def stage_fingerprint(project: Project, project_dir: Path, stage: str) -> str:
    """Hash of everything a stage's output depends on: version, stage parameters, upstream files."""
    work = project_dir / WORK_DIR
    base = {"stage": stage, "version": __version__, "project": project.project,
            "reproducible": project.reproducible,
            "created": project.created if project.reproducible else None}
    counts_sha = sha256_file(project.counts_path(project_dir))
    if stage == "prepare":
        return _fingerprint({**base, "counts": counts_sha,
                             "samplesheet": sha256_file(project.samplesheet_path(project_dir)),
                             "design": project.design.model_dump(mode="json")})
    if stage == "differential":
        return _fingerprint({**base, "counts": counts_sha, "alpha": project.differential.alpha,
                             "inputs": _tree_digest(work / "inputs")})
    if stage == "enrichment":
        spec = project.enrichment
        gmt, _ = _enrichment_gmt(project, project_dir)
        return _fingerprint({**base, "enrichment": spec.model_dump(mode="json"),
                             "gmt": sha256_file(gmt),
                             "differential": _tree_digest(work / "differential")})
    if stage == "package":
        root = find_crosscheck()
        return _fingerprint({**base, "output": project.output.package,
                             "alpha": project.differential.alpha,
                             "enrichment": project.enrichment.model_dump(mode="json"),
                             "theme_palette": project.theme_palette or "default",
                             "gene_sets": project.gene_sets or [],
                             "inputs": _tree_digest(work / "inputs"),
                             "differential": _tree_digest(work / "differential"),
                             "enrichment_dir": _tree_digest(work / "enrichment"),
                             "crosscheck": tool_version(root) if root else None})
    raise ValueError(f"未知阶段：{stage}")


def _checkpoint_current(project_dir: Path, stage: str, fingerprint: str, target: Path) -> bool:
    record = read_checkpoint(project_dir, stage)
    if not record or record.get("status") != "done" or record.get("fingerprint") != fingerprint:
        return False
    if not target.is_dir():
        return False
    return record.get("outputs") == tree_hashes(target)


def _interrupt_point(point: str) -> None:
    """Fault-injection hook for the resume tests (OP 1.4).

    When ``OMICSFLOW_INTERRUPT`` equals ``point`` the process dies immediately with
    ``os._exit(75)`` — no cleanup, no atexit, like a SIGKILL — so a test can kill a run
    at a known spot (``<stage>:before|during|after``) and check what ``--resume`` does.
    """
    if os.environ.get("OMICSFLOW_INTERRUPT") == point:
        os._exit(75)


def _gene_set_summary(work: Path) -> dict | None:
    """Version record of the gene set used, read back from work/enrichment/enrichment.json."""
    path = work / "enrichment" / "enrichment.json"
    if not path.is_file():
        return None
    info = json.loads(path.read_text(encoding="utf-8"))
    gs = info.get("gene_set") or {}
    return {
        "registered": bool(gs.get("registered")),
        "collection": gs.get("collection"),
        "collection_name": gs.get("collection_name"),
        "organism": gs.get("organism") or info.get("organism"),
        "label": gs.get("label") or info.get("gene_set_label"),
        "release": gs.get("release"),
        "file": gs.get("file") or info.get("gmt"),
        "sha256": gs.get("sha256"),
        "n_gene_sets": info.get("n_gene_sets_in_gmt"),
        "licence": gs.get("licence"),
        "source_url": gs.get("source_url"),
        "bundled": gs.get("bundled"),
    }


def run_project(project_dir: str | Path, *, resume: bool = False) -> dict:
    """Run the stages of a project and write ``run_manifest.json``; returns the manifest.

    Input validation (OP 1.3) runs first: any error refuses the run with a single
    :class:`InputError` listing every problem; warnings are printed and listed in the manifest.

    With ``resume=True`` a stage is skipped when its checkpoint fingerprint matches and its
    output tree still hashes to what the checkpoint recorded. Stages whose upstream changed
    (fingerprint differs) or whose outputs were touched (hash mismatch) are rebuilt from
    their ``.tmp`` directory and swapped in atomically.
    """
    from .runlog import RunLog
    from .validation import format_report, validate_project

    project_dir = Path(project_dir)
    validation = validate_project(project_dir)
    if not validation.ok:
        raise InputError("输入校验未通过（" + str(len(validation.errors)) + " 个错误）：\n"
                         + format_report(validation))
    for issue in validation.warnings:
        print(f"[validate] 警告 [{issue.code}] {issue.message}")
    project = Project.load(project_dir)
    if project.theme_palette:
        os.environ["OMICSFLOW_PALETTE"] = project.theme_palette
    if project.gene_sets:
        os.environ["OMICSFLOW_GENE_SETS"] = ",".join(project.gene_sets)

    work = project_dir / WORK_DIR
    work.mkdir(parents=True, exist_ok=True)
    started = now_stamp()
    total_started = time.time()
    stages: dict[str, dict] = {}
    builders = {
        "prepare": lambda tmp: _prepare_stage(project, project_dir, tmp),
        "differential": lambda tmp: _differential_stage(project, project_dir, work, tmp),
        "enrichment": lambda tmp: _enrichment_stage(project, project_dir, work, tmp),
        "package": lambda tmp: _package_stage(project, project_dir, tmp),
    }

    qc_summary = None
    log = RunLog(project_dir)
    log.emit("run_start", f"开始运行项目 {project.project}（OmicsFlow {__version__}）",
             project=project.project, version=__version__, resume=resume,
             reproducible=project.reproducible, warnings=len(validation.warnings))
    try:
        for name in STAGES:
            target = stage_target(project, project_dir, name)
            builder = builders[name]
            fingerprint = stage_fingerprint(project, project_dir, name)
            if resume and _checkpoint_current(project_dir, name, fingerprint, target):
                stages[name] = {"status": "skipped", "fingerprint": fingerprint, "started": None,
                                "finished": None, "seconds": 0.0}
                log.emit("stage_skip", f"跳过 {name}：输入与参数未变（指纹 {fingerprint[:12]}）",
                         stage=name, fingerprint=fingerprint)
                print(f"[project run] {name:<12} 跳过（输入与参数未变）")
                continue
            _interrupt_point(f"before:{name}")
            log.emit("stage_start", f"开始 {name}", stage=name, fingerprint=fingerprint)
            stage_started = now_stamp()
            t0 = time.time()

            def wrapped(tmp: Path, _name: str = name, _builder=builder):
                result = _builder(tmp)
                _interrupt_point(f"during:{_name}")
                return result

            _swap_dir(target, wrapped)
            elapsed = round(time.time() - t0, 2)
            outputs = tree_hashes(target)
            _write_checkpoint(project_dir, name, {
                "stage": name, "status": "done", "fingerprint": fingerprint,
                "started": stage_started, "finished": now_stamp(), "seconds": elapsed,
                "outputs": outputs,
            })
            stages[name] = {"status": "done", "fingerprint": fingerprint, "started": stage_started,
                            "finished": now_stamp(), "seconds": elapsed}
            log.emit("stage_done", f"完成 {name}（{elapsed} 秒，{len(outputs)} 个文件）",
                     stage=name, seconds=elapsed, files=len(outputs), fingerprint=fingerprint)
            _interrupt_point(f"after:{name}")
        qc_file = work / "inputs" / "qc.json"
        if qc_file.is_file():
            qc_data = json.loads(qc_file.read_text(encoding="utf-8"))
            qc_summary = {
                "status": qc_data["status"],
                "recommend_delivery": qc_data["recommend_delivery"],
                "verdict": qc_data["verdict"],
                "issues": [{"code": i["code"], "severity": i["severity"]} for i in qc_data["issues"]],
            }
            log.emit("qc", f"质控：{qc_data['verdict']}", status=qc_data["status"],
                     recommend_delivery=qc_data["recommend_delivery"])
            print(f"[qc] 状态 {qc_data['status']}：{qc_data['verdict']}")
        log.emit("run_done", f"运行完成（{round(time.time() - total_started, 2)} 秒）",
                 seconds=round(time.time() - total_started, 2),
                 stages={name: info["status"] for name, info in stages.items()})
    except OmicsFlowError as exc:
        log.emit("run_failed", str(exc), level="error", code=exc.code,
                 severity=exc.severity.value, exit_code=exc.exit_code)
        raise
    except BaseException as exc:
        log.emit("run_failed", f"{type(exc).__name__}: {exc}", level="error",
                 code="E_INTERNAL", severity="fatal", exit_code=5)
        raise
    finally:
        log.close()

    results = project.results_path(project_dir)
    manifest = {
        "schema": MANIFEST_SCHEMA,
        "omicsflow_version": __version__,
        "project": project.project,
        "created": project.created,
        "reproducible": project.reproducible,
        "resumed": bool(resume),
        "started": started,
        "completed": now_stamp(),
        "total_seconds": round(time.time() - total_started, 2),
        "parameters": project.to_dict(),
        "inputs": {
            "counts": {"path": project.inputs.counts,
                       "sha256": sha256_file(project.counts_path(project_dir)),
                       "bytes": project.counts_path(project_dir).stat().st_size},
            "samplesheet": {"path": project.inputs.samplesheet,
                            "sha256": sha256_file(project.samplesheet_path(project_dir)),
                            "bytes": project.samplesheet_path(project_dir).stat().st_size},
        },
        "environment": environment_info(),
        "stages": stages,
        "outputs": {"work": tree_hashes(work), "results": tree_hashes(results)},
        "normalisations": list(NORMALISATIONS) if project.reproducible else [],
        "warnings": [issue.to_dict() for issue in validation.warnings],
        "qc": qc_summary,
        "gene_sets": _gene_set_summary(work),
    }
    (project_dir / MANIFEST_NAME).write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return manifest


def project_status(project_dir: str | Path) -> list[dict]:
    """Per-stage checkpoint state: ``missing`` / ``current`` / ``stale`` (+ fingerprint)."""
    project_dir = Path(project_dir)
    project = Project.load(project_dir)
    rows: list[dict] = []
    for name in STAGES:
        record = read_checkpoint(project_dir, name)
        try:
            fingerprint = stage_fingerprint(project, project_dir, name)
        except Exception as exc:  # missing input files, missing gmt, ...
            rows.append({"stage": name, "status": "unknown", "detail": str(exc)})
            continue
        if record is None or record.get("status") != "done":
            rows.append({"stage": name, "status": "missing", "fingerprint": fingerprint})
            continue
        target = stage_target(project, project_dir, name)
        current = _checkpoint_current(project_dir, name, fingerprint, target)
        rows.append({"stage": name, "status": "current" if current else "stale",
                     "fingerprint": fingerprint, "recorded": record.get("fingerprint"),
                     "files": len(record.get("outputs", {})), "seconds": record.get("seconds"),
                     "finished": record.get("finished")})
    return rows


# ----------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------
def cmd_project_help(args) -> int:
    print("用法：omicsflow project <init|validate|run|status> --dir <项目目录>（各操作的参数见 "
          "omicsflow project <操作> --help）")
    return 2


def cmd_project_init(args) -> int:
    name = getattr(args, "name", None)
    raw_sets = getattr(args, "gene_sets", None)
    gene_sets = [x.strip() for x in raw_sets.split(",") if x.strip()] if raw_sets else None
    project = init_project(args.dir, name=name, counts=args.counts, samplesheet=args.samplesheet,
                           assume_yes=bool(getattr(args, "yes", False)),
                           palette=getattr(args, "palette", None), gene_sets=gene_sets)
    print(f"[project init] 项目目录：{Path(args.dir).resolve()}")
    print(f"               参数文件：{Path(args.dir) / PROJECT_FILE}")
    print(f"               分组水平：{', '.join(project.design.levels)}；"
          f"{len(project.design.contrasts)} 个对比；"
          f"基因集：{project.enrichment.organism or project.enrichment.gmt}")
    print("               下一步：omicsflow project validate --dir " + str(args.dir)
          + "，然后 omicsflow project run --dir " + str(args.dir))
    return 0


def cmd_project_run(args) -> int:
    directory = Path(args.dir)
    if getattr(args, "palette", None):
        os.environ["OMICSFLOW_PALETTE"] = args.palette
    if getattr(args, "gene_sets", None):
        os.environ["OMICSFLOW_GENE_SETS"] = args.gene_sets
    manifest = run_project(directory, resume=bool(getattr(args, "resume", False)))
    print(f"[project run] 项目：{manifest['project']}（OmicsFlow {manifest['omicsflow_version']}）")
    for name in STAGES:
        info = manifest["stages"][name]
        if info.get("status") == "skipped":
            print(f"  {name:<12} 跳过（输入与参数未变）")
        else:
            print(f"  {name:<12} 完成（{info['seconds']} 秒）")
    results = manifest["outputs"]["results"]
    print(f"  交付包：{directory / manifest['parameters']['output']['package']}"
          f"（{len(results)} 个文件，{sum(v['bytes'] for v in results.values())} 字节）")
    print(f"  运行清单：{directory / MANIFEST_NAME}")
    qc = manifest.get("qc")
    if qc:
        print(f"  质控：{qc['status']}（{qc['verdict']}）")
    return 0


def cmd_project_status(args) -> int:
    directory = Path(args.dir)
    rows = project_status(directory)
    print(f"[project status] {directory}")
    labels = {"missing": "未运行", "current": "有效", "stale": "已过期（上游或输出变了）", "unknown": "无法判断"}
    for row in rows:
        status = labels.get(row["status"], row["status"])
        if row["status"] == "unknown":
            print(f"  {row['stage']:<12} {status}：{row['detail']}")
        elif row["status"] == "missing":
            print(f"  {row['stage']:<12} {status}")
        else:
            print(f"  {row['stage']:<12} {status}；指纹 {row['fingerprint'][:12]}，"
                  f"{row.get('files', 0)} 个文件，{row.get('seconds', 0)} 秒，{row.get('finished', '')}")
    return 0
