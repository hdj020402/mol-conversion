"""
Molecular Conversion Tools

A comprehensive toolkit for molecular structure format conversion,
focusing on XYZ format processing with support for multiple output formats.

Features:
- Memory-to-memory conversion with dual bond-perception backends (RDKit + Open Babel)
- GCN-based molecular encoding
- Multi-frame XYZ string parsing
"""

__version__ = "0.4.0"
__author__ = "Dejun Hu"
__email__ = "hudejun2002@gmail.com"
__license__ = "MIT"

import logging
from typing import Literal

# Core classes that don't require Open Babel
from .memory_conversion import MemoryConverter
from .gcn_encoding import GCNEncoder
from .utils import split_multiframe_xyz, split_multiframe_xyz_with_comments

# ------------------------------------------------------------------
# Application logger
# ------------------------------------------------------------------

logger = logging.getLogger("mol_conversion")
logger.setLevel(logging.ERROR)
handler = logging.StreamHandler()
handler.setFormatter(logging.Formatter("%(levelname)-5s mol_conversion: %(message)s"))
logger.addHandler(handler)

# Log level type
LogLevel = Literal["none", "error", "warning", "info", "debug"]

def set_backend_log_level(level: LogLevel) -> None:
    """
    Set the log level for backend libraries (RDKit + Open Babel).

    These libraries are noisy by default — they emit many low-level
    warnings during normal operation.  The default level is ``"error"``,
    which is usually sufficient.  Use ``"none"`` to silence them
    completely.

    Args:
        level: One of ``"none"``, ``"error"``, ``"warning"``, ``"info"``,
            ``"debug"``.
    """
    level = level.lower()
    valid_levels = ("none", "error", "warning", "info", "debug")
    if level not in valid_levels:
        raise ValueError(f"Invalid log level {level!r}. Must be one of: {valid_levels}")

    from rdkit import RDLogger
    rdlogger = RDLogger.logger()

    if level == "none":
        RDLogger.DisableLog('rdApp.*')
    elif level == "error":
        rdlogger.setLevel(RDLogger.ERROR)
    elif level == "warning":
        rdlogger.setLevel(RDLogger.WARNING)
    elif level == "info":
        rdlogger.setLevel(RDLogger.INFO)
    elif level == "debug":
        rdlogger.setLevel(RDLogger.DEBUG)

    from openbabel import openbabel

    level_map = {
        "error": 0,
        "warning": 1,
        "info": 2,
        "debug": 3,
    }

    if level == "none":
        openbabel.obErrorLog.StopLogging()
    else:
        openbabel.obErrorLog.SetOutputLevel(level_map[level])


def set_log_level(level: LogLevel) -> None:
    """
    Set the log level for mol_conversion application messages.

    The application logger emits messages about backend routing, charge
    inference, and format fallbacks.  The default level is ``"error"``
    (only errors are shown).  Set to ``"info"`` to see routing
    decisions.

    This does **not** affect RDKit or Open Babel library output — use
    :func:`set_backend_log_level` for that.

    Args:
        level: One of ``"none"``, ``"error"``, ``"warning"``, ``"info"``,
            ``"debug"``.
    """
    level = level.lower()
    valid_levels = ("none", "error", "warning", "info", "debug")
    if level not in valid_levels:
        raise ValueError(f"Invalid log level {level!r}. Must be one of: {valid_levels}")

    logger.setLevel(getattr(logging, level.upper()))


# Set default log level on import
set_backend_log_level("error")

__all__ = [
    "MemoryConverter",
    "GCNEncoder",
    "split_multiframe_xyz",
    "split_multiframe_xyz_with_comments",
    "set_log_level",
    "set_backend_log_level",
]
