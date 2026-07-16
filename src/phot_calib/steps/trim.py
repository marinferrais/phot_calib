"""Stage 2 — trim: overscan-trimmed working copies (DESIGN.md §4.2).

The raw data is never modified: trimmed copies go to ``datatrim/<night>``.
``ctx.traw`` keeps the raw filenames and gains a ``file_trimmed`` column
(object dtype: a fixed-width string column would silently truncate the longer
datatrim paths); ``ctx.twork`` is the working table the pixel stages use —
effective (trimmed) files and their sizes.
"""

import logging

import numpy as np
from astropy.io import fits

from phot_calib.fits_trim import fits_trim

logger = logging.getLogger(__name__)


def run_trim(ctx, rec):
    """Write the per-binning trimmed copies and build ``ctx.twork``."""
    traw = ctx.traw
    traw["file_trimmed"] = traw["filename"].astype(object)
    naxis1_work = np.asarray(traw["naxis1"]).copy()
    naxis2_work = np.asarray(traw["naxis2"]).copy()
    n_trimmed = 0
    for binning in set(traw["bin"]):
        trim_key = f"trimB{binning}"
        if trim_key not in ctx.obsparam.keys():
            continue
        trim = ctx.obsparam[trim_key]
        for i in np.where(traw["bin"] == binning)[0]:
            trimmed = fits_trim(traw["filename"][i], trim, outdir=ctx.dir_datatrim)
            traw["file_trimmed"][i] = str(trimmed)
            # keep image sizes in sync for shape-aware master matching
            hdr = fits.getheader(trimmed)
            naxis1_work[i] = hdr["NAXIS1"]
            naxis2_work[i] = hdr["NAXIS2"]
            n_trimmed += 1
        logger.info(f"Files B{binning} trimmed by {trim} -> {ctx.dir_datatrim}")
    rec["metrics"] = {"n_trimmed": n_trimmed}

    # working table for the pixel stages: effective (trimmed) files + sizes
    twork = traw.copy()
    twork["filename"] = traw["file_trimmed"].astype(object)
    twork["naxis1"] = naxis1_work
    twork["naxis2"] = naxis2_work
    ctx.twork = twork
