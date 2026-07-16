"""Stage 5 — plate-solve the calibrated frames and write the QC table
(DESIGN.md §4.5). The solve ladder lives in :mod:`phot_calib.fits_platesolve`
(orchestration) and :mod:`phot_calib.solve` (the pure library); this step
loops the calibrated groups, collects the per-frame QC rows and writes
``platesolve.ecsv``.
"""

import logging

from astropy.table import Table

from phot_calib.fits_platesolve import fits_platesolve

logger = logging.getLogger(__name__)


def run_platesolve(ctx, rec):
    """Solve every calibrated group; write ``platesolve.ecsv`` + metrics."""
    logger.info("Plate-solving calibrated images...")
    o = ctx.options
    qc_rows = []
    for files in ctx.files_calib_list:
        qc_rows += fits_platesolve(
            files,
            nstars=o.nstars,
            ncatalog=o.ncatalog,
            threshold=o.threshold,
            solver=o.solver,
            astrometry_cache=o.astrometry_cache,
            safe_mode=o.safe_mode,
            verbose=False,
            display=False,
            interactive=o.interactive,
            telescopes_path=o.telescopes_path,
        )
    if qc_rows:
        tqc = Table(rows=qc_rows)
        tqc.write(ctx.dir_datacalib / "platesolve.ecsv", format="ascii.ecsv", overwrite=True)
    n_solved = sum(1 for r in qc_rows if r["solved"])
    rec["metrics"] = {
        "n_frames": len(qc_rows),
        "n_solved": int(n_solved),
        "n_refined": int(sum(1 for r in qc_rows if r["solved"] and r["method"] == "refined")),
        "n_skipped": int(len(qc_rows) - n_solved),
    }
    logger.info(f"Plate-solving done; per-frame QC in {ctx.dir_datacalib / 'platesolve.ecsv'}")
