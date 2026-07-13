"""Science-frame calibration for one target/filter/binning group (DESIGN.md §4.4).

Selects the master set from the cumulative master log and applies it via eloy;
the strict policy skips the whole group (with a recorded reason) when any
master is missing.
"""

import logging

import numpy as np
from astropy.io import fits
from eloy import calibration
from tqdm.auto import tqdm

from phot_calib.steps.masters import (
    MAX_MASTER_AGE_DAYS,
    edit_header,
    get_mcalib,
    read_mcalibs,
)

logger = logging.getLogger(__name__)


def calibration_sequence(
    t, obsparam, logfile_mcalibs, dir_datacalib, max_age_days=MAX_MASTER_AGE_DAYS
):
    """Calibrate the science frames of one filter/binning group.

    Selects the nearest-in-time master bias/dark/flat from the master log
    (strict policy: the whole group is skipped if any master is missing) and
    writes the calibrated frames to ``dir_datacalib``.

    Parameters
    ----------
    t : Table, required
        Science-frame log restricted to a single filter and binning mode.
    max_age_days : float, optional
        Warn when a selected master is further than this from the science
        frames.

    Returns
    -------
    list of pathlib.Path
        The calibrated files written (empty if the group was skipped).
    """

    # get science files
    lights = t["filename"]

    # get master calib log table
    tmcalib = read_mcalibs(logfile_mcalibs)
    if tmcalib is None:
        logger.warning(
            f"Skipping calibration of {t['filter'][0]} B{t['bin'][0]}: "
            f"no master calibration log at {logfile_mcalibs}"
        )
        return []
    # select only master frame without filter or with same filter as the
    # science frames (read_mcalibs normalizes "no filter" to an empty string)
    tmcalib = tmcalib[(tmcalib["filter"] == "") | (tmcalib["filter"] == t["filter"][0])]
    if "readoutm" in t.colnames:
        readoutm = t["readoutm"][0]
    else:
        readoutm = None
    naxis = (t["naxis1"][0], t["naxis2"][0])
    mbias_file = get_mcalib(
        tmcalib,
        "BIAS",
        t["bin"][0],
        t["date_obs"][0],
        readoutm=readoutm,
        naxis=naxis,
        max_age_days=max_age_days,
    )
    mdark_file = get_mcalib(
        tmcalib,
        "DARK",
        t["bin"][0],
        t["date_obs"][0],
        readoutm=readoutm,
        naxis=naxis,
        max_age_days=max_age_days,
    )
    mflat_file = get_mcalib(
        tmcalib,
        "FLAT",
        t["bin"][0],
        t["date_obs"][0],
        filter=t["filter"][0],
        readoutm=readoutm,
        naxis=naxis,
        max_age_days=max_age_days,
    )
    # strict policy: skip this filter/binning group if any master is missing
    missing = [
        name
        for name, mfile in (
            ("bias", mbias_file),
            ("dark", mdark_file),
            ("flat", mflat_file),
        )
        if mfile is None
    ]
    if missing:
        logger.warning(
            f"Skipping calibration of {t['filter'][0]} B{t['bin'][0]}: "
            f"no master {', '.join(missing)} found"
        )
        return []

    mbias = fits.getdata(mbias_file)
    mdark = fits.getdata(mdark_file)
    mflat = fits.getdata(mflat_file)

    # create the output dir only now that a master set is available: a group
    # skipped by the strict policy above leaves no empty target subfolder behind
    dir_datacalib.mkdir(parents=True, exist_ok=True)

    files_calib = []
    for file in tqdm(lights):
        with fits.open(file, memmap=False) as hdul:
            data = hdul[0].data
            header = hdul[0].header
        exposure = header[obsparam["exptime"]]
        calib_data = calibration.calibrate(data, exposure, mdark, mflat, mbias)

        header = edit_header(
            header, mbias_file=mbias_file, mdark_file=mdark_file, mflat_file=mflat_file
        )
        # drop sub-seconds and replace ":" so the name is valid on Windows
        date4name = header[obsparam["date_obs"]].split(".")[0].replace(":", "-")
        calibname = f"{obsparam['observatory_abbrv']}_{date4name}_{header[obsparam['filter']]}.fits"
        calibname = dir_datacalib / calibname
        calib_data = calib_data.astype(np.float32)  # convert to float32
        fits.writeto(calibname, calib_data, header, overwrite=True)
        files_calib.append(calibname)

    return files_calib
