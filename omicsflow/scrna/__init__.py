"""OmicsFlow single-cell (scrna) engine.

Public API:
    run_scrna(...)   -> run the pipeline, write the delivery package, return a result dict
    cmd_scrna(args)  -> CLI handler for ``omicsflow scrna``

CLI contract: docs/CLI_CONTRACT_SC.md; pre-registered rules: docs/SC_SPATIAL_RULES.md.
"""

from __future__ import annotations

__version__ = "0.1.0"

from .common import ScrnaError  # noqa: E402,F401
from .run import build_parser, cmd_scrna, main, run_scrna  # noqa: E402,F401

__all__ = ["__version__", "ScrnaError", "run_scrna", "cmd_scrna", "build_parser", "main"]