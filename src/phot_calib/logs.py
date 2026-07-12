"""Logging setup for the pipeline (homogeneous with mophot's logs.py).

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
entry points call :func:`setup`.
"""

from __future__ import annotations

import logging
import sys
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

from tqdm.auto import tqdm

logger = logging.getLogger("phot_calib")
logger.setLevel(logging.DEBUG)
# Keep stdlib quiet when the package is imported as a library without setup().
logger.addHandler(logging.NullHandler())
logger.propagate = False

# Tag our own handlers so setup/teardown only ever touches these, never a
# handler a host application may have attached to the same logger.
_OWNED = "_phot_calib_owned"

_DATE_FMT = "%Y-%m-%d %H:%M:%S"


class _FileFormatter(logging.Formatter):
    """``time level step message`` — step is the child-logger suffix."""

    def __init__(self):
        super().__init__(
            "%(asctime)s %(levelname)-7s %(step)-13s %(message)s", datefmt=_DATE_FMT
        )

    def format(self, record):
        record.step = record.name.rsplit(".", 1)[-1]
        return super().format(record)


class _ConsoleFormatter(logging.Formatter):
    """Plain message on INFO/DEBUG; ``LEVEL: message`` for WARNING and above,
    so the terminal stays readable but problems still stand out."""

    def format(self, record):
        msg = record.getMessage()
        if record.levelno >= logging.WARNING:
            return f"{record.levelname}: {msg}"
        return msg


class TqdmHandler(logging.Handler):
    """Console handler that routes records through ``tqdm.write`` so log output
    does not clash with an active tqdm progress bar."""

    def emit(self, record):
        try:
            tqdm.write(self.format(record))
            self.flush()
        except Exception:
            self.handleError(record)


def setup(log_dir: Path | None = None, verbosity: int = 1) -> logging.Logger:
    """Attach a timestamped file handler (in ``log_dir``) and a tqdm console
    handler, and return the package logger.

    ``verbosity``: 0 -> warnings only on console, 1 -> INFO (the pipeline
    default, so progress lines show), 2+ -> DEBUG. A file-open failure is
    downgraded to a single stderr note — logging must never break a run.
    """
    teardown()  # idempotent: drop any handler we owned from a prior night

    if log_dir is not None:
        try:
            log_dir = Path(log_dir)
            log_dir.mkdir(parents=True, exist_ok=True)
            timestamp = datetime.now().strftime("%Y-%m-%dT%H-%M-%S")
            logfile = log_dir / f"{timestamp}.log"
            fh = logging.FileHandler(logfile, mode="a", encoding="utf-8")
            fh.setLevel(logging.DEBUG)
            fh.setFormatter(_FileFormatter())
            setattr(fh, _OWNED, True)
            logger.addHandler(fh)
            logger.info("Logging started -> %s", logfile)
        except OSError as exc:
            print(
                f"phot_calib: could not open log file ({exc}); "
                "file logging disabled for this run.",
                file=sys.stderr,
            )

    console_level = {0: logging.WARNING, 1: logging.INFO}.get(verbosity, logging.DEBUG)
    ch = TqdmHandler()
    ch.setLevel(console_level)
    ch.setFormatter(_ConsoleFormatter())
    setattr(ch, _OWNED, True)
    logger.addHandler(ch)

    quiet_dependency_warnings()
    return logger


def quiet_dependency_warnings() -> None:
    """Silence the non-actionable ``warnings.warn`` storms our dependencies
    emit on real data — chiefly astropy's per-frame WCS header "fixups"
    (``FITSFixedWarning``) when a telescope writes non-standard or deprecated
    keywords, plus FITS card-verification and erfa date noise.

    The pipeline's OWN warnings go through the logger (``logger.warning``), so
    they are untouched and still always shown. Process-global and idempotent.
    """
    import warnings

    for module, name in (
        ("astropy.wcs", "FITSFixedWarning"),
        ("astropy.io.fits.verify", "VerifyWarning"),
        ("erfa", "ErfaWarning"),
    ):
        try:
            category = getattr(__import__(module, fromlist=[name]), name)
        except Exception:
            continue
        warnings.filterwarnings("ignore", category=category)


def teardown(handlers: list[logging.Handler] | None = None) -> None:
    """Flush, close and detach the handlers we own (all of them if None).
    Safe to call when nothing was set up."""
    targets = (
        handlers
        if handlers is not None
        else [h for h in list(logger.handlers) if getattr(h, _OWNED, False)]
    )
    for h in targets:
        try:
            h.flush()
            h.close()
        except Exception:
            pass
        if h in logger.handlers:
            logger.removeHandler(h)


@contextmanager
def capture_warnings():
    """Collect WARNING+ messages emitted inside the block, so a stage's
    warnings can be replayed in an end-of-run summary (DESIGN.md §8)."""
    captured: list[str] = []

    class _Collector(logging.Handler):
        def emit(self, record):
            captured.append(record.getMessage())

    collector = _Collector(level=logging.WARNING)
    logger.addHandler(collector)
    try:
        yield captured
    finally:
        logger.removeHandler(collector)
