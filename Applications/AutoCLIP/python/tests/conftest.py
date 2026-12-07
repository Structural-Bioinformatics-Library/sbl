"""Ensure AutoCLIP tests import the workspace source tree ahead of installed SBL packages."""

from __future__ import annotations

from pathlib import Path
import sys

_AUTOCLIP_PYTHON = Path(__file__).resolve().parents[1]
_AUTOCLIP_SBL = _AUTOCLIP_PYTHON / "SBL"

for _path in (str(_AUTOCLIP_SBL), str(_AUTOCLIP_PYTHON)):
    if _path not in sys.path:
        sys.path.insert(0, _path)

try:
    import SBL  # type: ignore[import-not-found]
    if hasattr(SBL, "__path__") and str(_AUTOCLIP_SBL) not in SBL.__path__:
        SBL.__path__.insert(0, str(_AUTOCLIP_SBL))
except ImportError:
    pass
