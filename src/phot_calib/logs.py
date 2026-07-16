"""Logging setup for the pipeline (mechanics shared via photsuite_core.logs).

One hierarchical logger tree (``phot_calib``, ``phot_calib.pc_run``,
``phot_calib.fits_log``, ...), configured once per invocation by a CLI entry
point — never by library code:

* file handler: a timestamped ``<night>/<time>.log`` under the calibrated-data
  dir, ``time level step message`` so the log reads as a lab notebook;
* console handler routed through ``tqdm.write`` so progress bars and log lines
  do not clash: warnings always shown, INFO with ``-v`` / verbosity 1, DEBUG
  with ``-vv``;
* setup is idempotent and teardown closes handlers, so repeated runs in one
  process (a batch of nights) neither duplicate lines nor leave the file locked
  (matters on Windows, where an open handle blocks deletion/rename).

Library modules just call ``logging.getLogger(__name__)`` and log; only the
entry points call :func:`setup`. The handler/teardown/capture mechanics live
in :mod:`photsuite_core.logs`; this module keeps phot_calib's policy: the
timestamped per-night file, the tqdm console, INFO on the console by default.
"""

from __future__ import annotations

import logging
from datetime import datetime
from pathlib import Path

from photsuite_core import logs as _core
from photsuite_core.logs import (  # noqa: F401  (re-exported API)
    TqdmHandler,
    quiet_dependency_warnings,
)
from photsuite_core.logs import capture_warnings as _capture_warnings

logger = _core.init_package_logger("phot_calib")

# the attribute tagging handlers we own (owned by the shared core now);
# re-exported because tests identify our handlers through it
_OWNED = _core._OWNED


def setup(log_dir: Path | None = None, verbosity: int = 1) -> logging.Logger:
    """Attach a timestamped file handler (in ``log_dir``) and a tqdm console
    handler, and return the package logger.

    ``verbosity``: 0 -> warnings only on console, 1 -> INFO (the pipeline
    default, so progress lines show), 2+ -> DEBUG. A file-open failure is
    downgraded to a single stderr note — logging must never break a run.
    """
    teardown()  # idempotent: drop any handler we owned from a prior night

    if log_dir is not None:
        timestamp = datetime.now().strftime("%Y-%m-%dT%H-%M-%S")
        logfile = Path(log_dir) / f"{timestamp}.log"
        if _core.attach_file_handler(logger, logfile, step_width=13) is not None:
            logger.info("Logging started -> %s", logfile)

    _core.attach_console_handler(logger, verbosity, tqdm=True)
    quiet_dependency_warnings()
    return logger


def teardown(handlers: list[logging.Handler] | None = None) -> None:
    """Flush, close and detach the handlers we own (all of them if None).
    Safe to call when nothing was set up."""
    _core.teardown(logger, handlers)


def capture_warnings():
    """Collect WARNING+ messages emitted inside the block, so a stage's
    warnings can be replayed in an end-of-run summary (DESIGN.md §8)."""
    return _capture_warnings(logger)
