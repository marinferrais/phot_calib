"""Pipeline stages (DESIGN.md §4).

Each stage is ``run_<stage>(ctx, rec)`` in its own module; ``pc_run.main``
chains them and the ``pc <stage>`` subcommands run them alone. The scan/trim/
solve *logic* stays in the library modules (:mod:`phot_calib.fits_log`,
:mod:`phot_calib.fits_trim`, :mod:`phot_calib.solve`, :mod:`phot_calib.viz`);
the step modules orchestrate: load, call, write, log.
"""

from phot_calib.steps.base import Context, Options
from phot_calib.steps.calibrate import reload_calibrated, run_calibrate
from phot_calib.steps.ingest import run_ingest
from phot_calib.steps.masters import run_masters
from phot_calib.steps.platesolve import run_platesolve
from phot_calib.steps.report import run_report
from phot_calib.steps.trim import run_trim

__all__ = [
    "Context",
    "Options",
    "reload_calibrated",
    "run_calibrate",
    "run_ingest",
    "run_masters",
    "run_platesolve",
    "run_report",
    "run_trim",
]
