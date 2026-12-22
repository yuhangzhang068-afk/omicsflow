"""Error taxonomy and graded exit codes (OP 1.4).

Every error OmicsFlow raises on purpose is an :class:`OmicsFlowError` with:

* ``code``      — a stable machine-readable identifier (``E_INPUT``, ``E_ENGINE``, …);
* ``severity``  — ``recoverable`` (可恢复：重试或换输出目录通常能过),
                  ``needs_human`` (需人工：输入/环境要人来改),
                  ``fatal``      (致命：程序内部错误);
* ``hint``      — one line telling the user what to do next;
* ``exit_code`` — what the CLI returns: 3 needs_human, 4 recoverable, 5 fatal (2 is argparse usage).

The module-level subclasses keep the builtin bases (``ValueError`` / ``RuntimeError``) so that
existing ``except`` clauses keep working.
"""

from __future__ import annotations

from enum import Enum

USAGE_EXIT = 2


class Severity(str, Enum):
    RECOVERABLE = "recoverable"
    NEEDS_HUMAN = "needs_human"
    FATAL = "fatal"


SEVERITY_LABELS = {
    Severity.RECOVERABLE: "可恢复",
    Severity.NEEDS_HUMAN: "需人工",
    Severity.FATAL: "致命",
}

SEVERITY_EXIT_CODES = {
    Severity.RECOVERABLE: 4,
    Severity.NEEDS_HUMAN: 3,
    Severity.FATAL: 5,
}


class OmicsFlowError(Exception):
    """Base class: code + severity + hint + exit code."""

    code = "E_OMICSFLOW"
    severity = Severity.NEEDS_HUMAN
    hint = ""

    def __init__(self, message: str = "", *, code: str | None = None,
                 severity: Severity | str | None = None, hint: str | None = None,
                 exit_code: int | None = None):
        super().__init__(message)
        if code is not None:
            self.code = code
        if severity is not None:
            self.severity = Severity(severity)
        if hint is not None:
            self.hint = hint
        self.exit_code = SEVERITY_EXIT_CODES[self.severity] if exit_code is None else exit_code

    def to_dict(self) -> dict:
        return {
            "code": self.code,
            "severity": self.severity.value,
            "severity_label": SEVERITY_LABELS[self.severity],
            "message": str(self),
            "hint": self.hint,
            "exit_code": self.exit_code,
        }


class InputError(OmicsFlowError, ValueError):
    code = "E_INPUT"
    severity = Severity.NEEDS_HUMAN
    hint = "检查输入文件与 project.yaml；先运行 omicsflow validate --dir <项目目录> 看完整问题列表"


class EngineError(OmicsFlowError, RuntimeError):
    code = "E_ENGINE"
    severity = Severity.NEEDS_HUMAN
    hint = "检查计数矩阵 / 样本表 / 对比定义；omicsflow validate 能提前发现大多数问题"


class EnrichmentError(OmicsFlowError, RuntimeError):
    code = "E_ENRICHMENT"
    severity = Severity.NEEDS_HUMAN
    hint = "检查基因集 GMT 与物种是否匹配、min_size/max_size 是否合适"


class DeliveryError(OmicsFlowError, RuntimeError):
    code = "E_DELIVERY"
    severity = Severity.NEEDS_HUMAN
    hint = "换一个空目录，或先清空目标目录里的旧交付包"


class ReportError(OmicsFlowError, RuntimeError):
    code = "E_REPORT"
    severity = Severity.NEEDS_HUMAN
    hint = "先确认交付包完整（delivery.json 存在），再重新运行 omicsflow report --package <包目录>"


class ClaimsPackError(OmicsFlowError, RuntimeError):
    code = "E_CLAIMS_PACK"
    severity = Severity.NEEDS_HUMAN
    hint = "检查交付包里的差异表/富集表是否完整"


class CrosscheckError(OmicsFlowError, RuntimeError):
    code = "E_CROSSCHECK"
    severity = Severity.RECOVERABLE
    hint = "确认 .cache/vendor/agent-crosscheck 或 CROSSCHECK_DIR 指向可运行的 crosscheck"


class DemoError(OmicsFlowError, RuntimeError):
    code = "E_DEMO"
    severity = Severity.RECOVERABLE
    hint = "重跑 omicsflow demo；数据校验失败会重新下载演示数据"