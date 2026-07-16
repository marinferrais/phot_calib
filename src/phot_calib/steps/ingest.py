"""Stage 1 — ingest: scan headers, build the night table, update the year log
(DESIGN.md §4.1). The scan/table logic lives in :mod:`phot_calib.fits_log`;
this step calls it, logs the night summary and records the file counts.
"""

import logging

import numpy as np

from phot_calib.fits_log import fits_log

logger = logging.getLogger(__name__)


def run_ingest(ctx, rec):
    """Scan the raw night into ``ctx.traw`` and resolve the observatory."""
    traw, logfile_raw, obsparam, date_obs = fits_log(
        ctx.dir_dataraw, telescopes_path=ctx.options.telescopes_path
    )
    ctx.traw = traw
    ctx.obsparam = obsparam
    ctx.date_obs = date_obs
    ctx.manifest.data["observatory"] = obsparam["observatory_abbrv"]
    # paths of the cumulative master log and the per-frame night table product
    ctx.logfile_mcalibs = (
        ctx.obs_root / "datacalib" / f"{obsparam['observatory_abbrv']}_mcalibs.ecsv"
    )
    ctx.tprod_path = ctx.dir_datacalib / f"{obsparam['observatory_abbrv']}_{date_obs}.ecsv"

    logger.info(f"Processing data in {ctx.dir_dataraw}")
    logger.info(f"Raw data logged in {logfile_raw}")
    logger.info(f"Date of observation: {date_obs}")
    logger.info(f"Observatory: {obsparam['observatory_name']}")
    logger.info(f"Telescope: {obsparam['telescope']}")
    logger.info(f"Instrument: {obsparam['instrument']}")
    logger.info(f"Found {len(traw)} fits files in {ctx.dir_dataraw}")

    # one summary line per binning, with per-filter counts for FLAT/LIGHT,
    # e.g. "Files B2: BIAS 11 | DARK 11 | FLAT 32 (I 16, R 16) | LIGHT 214"
    for binning in sorted(set(traw["bin"])):
        traw_b = traw[traw["bin"] == binning]
        parts = []
        for typ in ("BIAS", "DARK", "FLAT", "LIGHT"):
            traw_bt = traw_b[traw_b["type"] == typ]
            part = f"{typ} {len(traw_bt)}"
            if typ in ("FLAT", "LIGHT") and len(traw_bt) > 0:
                per_filter = ", ".join(
                    f"{flt} {np.count_nonzero(traw_bt['filter'] == flt)}"
                    for flt in sorted(set(traw_bt["filter"]))
                )
                part = f"{part} ({per_filter})"
            parts.append(part)
        logger.info(f"Files B{binning}: " + " | ".join(parts))
    rec["metrics"] = {"n_files": len(traw)}
