"""Science-frame calibration for one target/filter/binning group (DESIGN.md §4.4).

Selects the master set from the cumulative master log and applies it via eloy;
the strict policy skips the whole group (with a recorded reason) when any
master is missing.
"""

import logging
from pathlib import Path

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
    # policy: a master listed in require_masters must exist (else skip the
    # group); a missing non-required master is a no-op — its neutral element
    # (bias 0 / dark 0 / flat 1) so eloy's calibrate is called unchanged.
    # This is what lets bias-less CMOS or flat-less workflows calibrate.
    require = obsparam.get("require_masters", ("bias", "dark", "flat"))
    neutral = {"bias": 0.0, "dark": 0.0, "flat": 1.0}
    master_files = {"bias": mbias_file, "dark": mdark_file, "flat": mflat_file}
    missing_required = [
        name for name in ("bias", "dark", "flat") if master_files[name] is None and name in require
    ]
    if missing_required:
        logger.warning(
            f"Skipping calibration of {t['filter'][0]} B{t['bin'][0]}: "
            f"no master {', '.join(missing_required)} found"
        )
        return []
    missing_optional = [name for name in ("bias", "dark", "flat") if master_files[name] is None]
    if missing_optional:
        logger.info(
            f"Calibrating {t['filter'][0]} B{t['bin'][0]} without master "
            f"{', '.join(missing_optional)} (not required for this instrument)"
        )

    mbias = fits.getdata(mbias_file) if mbias_file is not None else neutral["bias"]
    mdark = fits.getdata(mdark_file) if mdark_file is not None else neutral["dark"]
    mflat = fits.getdata(mflat_file) if mflat_file is not None else neutral["flat"]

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


def reload_calibrated(tprod_path):
    """Rebuild the per-group calibrated-file lists from a previous run's night
    table (its ``file_calib`` column), or None when no usable table exists."""
    from astropy.io import ascii

    from phot_calib.steps.masters import _absolutize_paths

    tprod_path = Path(tprod_path)
    if not tprod_path.is_file():
        return None
    t = ascii.read(tprod_path, format="ecsv")
    if "file_calib" not in t.colnames:
        return None
    col = t["file_calib"]
    if hasattr(col, "filled"):  # ECSV reads empty strings back as masked
        col = col.filled("")
    root = tprod_path.parents[2]  # <obs>/datacalib/<night>/<table> -> <obs>
    groups = {}
    for entry in col:
        entry = str(entry).strip()
        if not entry:
            continue
        path = Path(_absolutize_paths([entry], root)[0])
        if path.is_file():
            groups.setdefault(path.parent, []).append(path)
    return [sorted(files) for _, files in sorted(groups.items())]


def run_calibrate(ctx, rec):
    """Stage 4 — calibrate the science frames per target/filter/binning group
    and persist the per-frame night table (DESIGN.md §4.4)."""
    from phot_calib import logs
    from phot_calib.naming import target_dirname
    from phot_calib.steps.masters import _relativize_paths

    traw, twork = ctx.traw, ctx.twork
    traw["file_calib"] = np.array([""] * len(traw), dtype=object)
    rec["groups"] = []
    sci_mask = np.asarray(twork["type"] == "LIGHT")
    for binning in set(twork["bin"][sci_mask]):
        bin_mask = sci_mask & (twork["bin"] == binning)
        for filter_name in set(twork["filter"][bin_mask]):
            filt_mask = bin_mask & (twork["filter"] == filter_name)
            for obj in set(twork["object"][filt_mask]):
                sel = np.where(filt_mask & (twork["object"] == obj))[0]
                target = target_dirname(obj)
                subdir = ctx.dir_datacalib / (
                    f"{target}_{ctx.obsparam['observatory_abbrv']}_{ctx.date_obs}_{filter_name}"
                )
                logger.info(
                    f"Building calibrated images {target} {filter_name} - "
                    f"B{binning} -> {subdir.name}"
                )
                with logs.capture_warnings() as group_warnings:
                    files_calib = calibration_sequence(
                        twork[sel],
                        ctx.obsparam,
                        ctx.logfile_mcalibs,
                        subdir,
                        max_age_days=ctx.options.max_master_age,
                    )
                ctx.files_calib_list.append(files_calib)
                for i, f in zip(sel, files_calib):
                    traw["file_calib"][i] = str(f)
                rec["groups"].append(
                    {
                        "group": f"{target}/{filter_name}/B{binning}",
                        "n_frames": len(files_calib),
                        "skipped": None
                        if files_calib
                        else ("; ".join(group_warnings) or "no master set"),
                    }
                )
    rec["metrics"] = {
        "n_frames": int(sum(len(fc) for fc in ctx.files_calib_list)),
        "n_groups_ok": int(sum(1 for fc in ctx.files_calib_list if fc)),
        "n_groups": len(ctx.files_calib_list),
    }
    logger.info(f"Image calibration done in {ctx.dir_datacalib}")

    # persist the night table (paths relative to the observatory root so the
    # tree stays portable; empty file_calib = frame not calibrated)
    tprod = traw.copy()
    for col in ("filename", "file_trimmed", "file_calib"):
        tprod[col] = [
            _relativize_paths([p], ctx.obs_root)[0] if str(p).strip() else "" for p in tprod[col]
        ]
    tprod.write(ctx.tprod_path, format="ascii.ecsv", overwrite=True)
    logger.info(f"Night table written to {ctx.tprod_path}")
