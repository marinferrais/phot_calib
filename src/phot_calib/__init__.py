"""phot_calib — astronomical image calibration pipeline.

Turns raw FITS frames into bias/dark/flat-calibrated, optionally plate-solved
images (see DESIGN.md) that ``mophot`` can ingest directly. The raw data is
never modified; every stage reads and writes files, and every run is logged.

The public API is imported lazily so ``import phot_calib`` stays cheap.
"""

from __future__ import annotations

import importlib

__version__ = "0.1.0"

# name -> module holding it; resolved on first attribute access
_LAZY = {
    "Config": ".config",
    "fits_log": ".fits_log",
    "fits_trim": ".fits_trim",
    "fits_platesolve": ".fits_platesolve",
    "main": ".pc_run",
    "run_nights": ".pc_run",
}


def __getattr__(name: str):
    if name in _LAZY:
        module = importlib.import_module(_LAZY[name], __name__)
        return getattr(module, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(list(globals()) + list(_LAZY))
