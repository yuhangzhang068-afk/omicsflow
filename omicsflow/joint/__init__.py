"""OmicsFlow bulk + single-cell joint analysis (deconvolution, mapping, pseudo-bulk DE).

Public entry point: ``omicsflow joint`` (``.run.cmd_joint`` / ``.run.run_joint``).
"""

from __future__ import annotations

__version__ = "0.1.0"

from .common import JointError  # noqa: E402,F401
from .run import build_parser, cmd_joint, main, run_joint  # noqa: E402,F401

__all__ = ["__version__", "JointError", "run_joint", "cmd_joint", "build_parser", "main"]
