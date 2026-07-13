#!/usr/bin/env -S uv run --script

"""PC_RUN - Calibration of astronomical images pipeline
            Rely on eloy (https://github.com/lgrcia/eloy) for the calibration.

Orchestration only: the stages live in ``fits_log`` (ingest), ``fits_trim``,
``steps.masters``, ``steps.calibrate``, ``fits_platesolve`` and ``viz`` (the
night video); ``main`` chains them for one night and ``run_nights`` batches
nights with failure isolation.

creation : FEB 2026
"""

#
# --- IMPORTS -----------------------------------------------------------------
#

import argparse
import logging
import time
from datetime import timedelta
from pathlib import Path

import numpy as np
from astropy.io import fits

# pipeline-specific imports
from phot_calib import logs
from phot_calib.fits_log import fits_log
from phot_calib.fits_platesolve import fits_platesolve
from phot_calib.fits_trim import fits_trim
from phot_calib.viz import make_video

# stage logic lives in phot_calib.steps / naming; re-exported here so existing
# callers and tests can keep using the historical pc_run.* names.
from phot_calib.naming import (  # noqa: F401
    format_target_name,
    is_comet,
    resolve_target,
    target_dirname,
)
from phot_calib.steps.calibrate import calibration_sequence
from phot_calib.steps.masters import (  # noqa: F401
    MAX_MASTER_AGE_DAYS,
    _absolutize_paths,
    _relativize_paths,
    edit_header,
    get_mcalib,
    make_mcalibs,
    read_mcalibs,
    update_mcalibs,
)

#
# --- FUNCTIONS ---------------------------------------------------------------
#


def setup_logger(log_dir: Path, name: str = "phot_calib"):
    """Configure the package logger for one run (thin wrapper over ``logs.setup``).

    Kept for backward compatibility; the logging mechanics (owned-handler
    setup/teardown, tqdm-aware console, dependency-warning suppression) live in
    ``phot_calib.logs`` so they are shared with the rest of the suite. Writes a
    timestamped file under ``log_dir`` and shows INFO on the console.
    """
    return logs.setup(log_dir, verbosity=1)


def main(
    dir_dataraw,
    display=False,
    plate_solve=False,
    safe_mode=False,
    nstars=15,
    ncatalog=30,
    threshold=20,
    interactive=False,
    telescopes_path=None,
    nmin=5,
    max_master_age=MAX_MASTER_AGE_DAYS,
    video=True,
    fps=5,
    solver="twirl",
    astrometry_cache=None,
    verbosity=1,
):
    """Process one night: log, trim, build masters, calibrate, video.

    Parameters
    ----------
    dir_dataraw : pathlib.Path, required
        Night directory, expected at ``<observatory>/dataraw/<night>``.
    ncatalog : int, optional
        Brightest catalog stars used for the twirl blind solve.
    nmin : int, optional
        Minimum number of frames required to build a master frame.
    max_master_age : float, optional
        Warn when a reused master is older than this (days).
    video : bool, optional
        Make the MP4 of the calibrated science frames.
    fps : int, optional
        Frames per second of the video.
    verbosity : int, optional
        Console verbosity (1 = INFO, the historical behaviour; 2+ = DEBUG).
    """
    t0 = time.monotonic()
    # guard the expected layout; a mislaid path would otherwise silently
    # create datacalib/datatrim trees somewhere surprising
    if dir_dataraw.parent.name != "dataraw":
        raise ValueError(
            "Expected the night directory to sit in a 'dataraw' folder "
            f"(<observatory>/dataraw/<night>), got: {dir_dataraw}"
        )
    dir_datacalib = dir_dataraw.parent.parent / "datacalib" / dir_dataraw.name
    dir_datacalib.mkdir(parents=True, exist_ok=True)

    # start logs; run logs go next to the calibrated data so the raw data
    # directory stays pristine
    logger = logs.setup(dir_datacalib, verbosity=verbosity)

    # make logs of the raw data and get the telescope specific params dict
    traw, logfile_raw, obsparam, date_obs = fits_log(
        dir_dataraw, telescopes_path=telescopes_path
    )
    files = traw["filename"]  # list of file names
    logger.info(f"Processing data in {dir_dataraw}")
    logger.info(f"Raw data logged in {logfile_raw}")
    logger.info(f"Date of observation: {date_obs}")
    logger.info(f"Observatory: {obsparam['observatory_name']}")
    logger.info(f"Telescope: {obsparam['telescope']}")
    logger.info(f"Instrument: {obsparam['instrument']}")
    logger.info(f"Found {len(files)} fits files in {dir_dataraw}")

    # one summary line per binning, with per-filter counts for FLAT/LIGHT,
    # e.g. "Files B2: BIAS 11 | DARK 11 | FLAT 32 (I 16, R 16) | LIGHT 214 (R 214)"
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

    # trim images: raw data is left untouched; trimmed copies go to a sibling
    # datatrim/<night> dir and the in-memory paths are updated to point there.
    # The column must hold Python objects first: it is sized to the longest raw
    # path, and the (longer) datatrim paths would be silently truncated on
    # assignment into a fixed-width string column.
    traw["filename"] = traw["filename"].astype(object)
    dir_datatrim = dir_dataraw.parent.parent / "datatrim" / dir_dataraw.name
    for binning in set(traw["bin"]):
        trim_key = f"trimB{binning}"
        if trim_key not in obsparam.keys():
            continue
        trim = obsparam[trim_key]
        for i in np.where(traw["bin"] == binning)[0]:
            trimmed = fits_trim(traw["filename"][i], trim, outdir=dir_datatrim)
            traw["filename"][i] = str(trimmed)
            # keep image sizes in sync for shape-aware master matching
            hdr = fits.getheader(trimmed)
            traw["naxis1"][i] = hdr["NAXIS1"]
            traw["naxis2"][i] = hdr["NAXIS2"]
        logger.info(f"Files B{binning} trimmed by {trim} -> {dir_datatrim}")

    # get master calibs log file (a legacy .log is migrated on first use)
    logfile_mcalibs = f"{obsparam['observatory_abbrv']}_mcalibs.ecsv"
    logfile_mcalibs = dir_dataraw.parents[1] / "datacalib" / logfile_mcalibs
    # make master frames
    if len(traw[traw["type"] != "LIGHT"]) == 0:
        logger.info("No calibration frame to process")
    else:
        for binning in set(traw["bin"]):
            traw_b = traw[traw["bin"] == binning]
            logger.info(f"Building B{binning} master calibrations...")
            make_mcalibs(
                traw_b,
                obsparam,
                logfile_mcalibs,
                dir_datacalib,
                nmin=nmin,
                display=display,
                max_age_days=max_master_age,
            )
        logger.info(f"Master calibrations built and logged to {logfile_mcalibs}")

    # calibration: one subfolder per target and filter, so calibrated frames
    # are grouped as datacalib/<night>/<target>_<abbrv>_<date>_<filter>/
    # (master frames stay in the datacalib/<night> root).
    tsci = traw[traw["type"] == "LIGHT"]
    files_calib_list = []
    for binning in set(tsci["bin"]):
        tsci_b = tsci[tsci["bin"] == binning]
        for filter in set(tsci_b["filter"]):
            tsci_bf = tsci_b[tsci_b["filter"] == filter]
            for obj in set(tsci_bf["object"]):
                tsci_bfo = tsci_bf[tsci_bf["object"] == obj]
                target = target_dirname(obj)
                subdir = dir_datacalib / (
                    f"{target}_{obsparam['observatory_abbrv']}_{date_obs}_{filter}"
                )
                logger.info(
                    f"Building calibrated images {target} {filter} - B{binning} "
                    f"-> {subdir.name}"
                )
                files_calib = calibration_sequence(
                    tsci_bfo,
                    obsparam,
                    logfile_mcalibs,
                    subdir,
                    max_age_days=max_master_age,
                )
                files_calib_list.append(files_calib)
    logger.info(f"Image calibration done in {dir_datacalib}")

    # plate-solving
    if plate_solve:
        logger.info("Plate-solving calibrated images...")
        for files in files_calib_list:
            fits_platesolve(
                files,
                nstars=nstars,
                ncatalog=ncatalog,
                threshold=threshold,
                solver=solver,
                astrometry_cache=astrometry_cache,
                safe_mode=safe_mode,
                verbose=False,
                display=False,
                interactive=interactive,
                telescopes_path=telescopes_path,
            )
        logger.info("Plate-solving done")

    # make logs of the calibrated data
    try:
        tcalib, logfile_sci, _, _ = fits_log(
            dir_datacalib, telescopes_path=telescopes_path
        )
    except ValueError:
        logger.warning(
            f"No calibrated data found in {dir_datacalib}: "
            "skipping calibrated data log and video"
        )
        tcalib = None
    if tcalib is not None:
        logger.info(f"Calibrated data logged in {logfile_sci}")

        # make video of the calibrated science images (not the master frames,
        # which live in the same directory)
        tlights = tcalib[tcalib["type"] == "LIGHT"]
        if not video:
            logger.info("Video disabled (--no-video)")
        elif len(tlights) == 0:
            logger.warning("No calibrated science frame: skipping video")
        else:
            logger.info("Making video of calibrated images")
            video_out = make_video(tlights, obsparam, date_obs, dir_datacalib, fps=fps)
            logger.info(f"Video saved at {video_out}")

    # per-night summary
    n_frames = sum(len(fc) for fc in files_calib_list)
    n_ok = sum(1 for fc in files_calib_list if fc)
    elapsed = timedelta(seconds=round(time.monotonic() - t0))
    logger.info(
        f"Night {date_obs} done: {n_frames} frames calibrated "
        f"({n_ok}/{len(files_calib_list)} filter/binning groups), elapsed {elapsed}"
    )


def run_nights(dir_dataraw_list, **kwargs):
    """Process each night independently: a failure in one night is logged and
    the batch continues with the next one.

    Returns the list of night names that failed.
    """
    failed = []
    for dir_dataraw in dir_dataraw_list:
        try:
            main(dir_dataraw, **kwargs)
        except Exception:
            logging.getLogger("phot_calib").exception(
                f"Night {dir_dataraw.name} failed; continuing with the next night"
            )
            failed.append(dir_dataraw.name)
    if failed:
        logging.getLogger("phot_calib").warning(
            f"{len(failed)}/{len(dir_dataraw_list)} night(s) failed: "
            f"{', '.join(failed)}"
        )
    return failed


def read_listraw(listraw):
    """Night directories listed in a listraw file, resolved relative to it.

    One folder name per line; blank lines and lines starting with ``#`` are
    ignored.
    """
    listraw = Path(listraw).resolve()
    dir_dataraw_list = []
    with open(listraw, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            dir_dataraw_list.append(listraw.parent / line)
    return dir_dataraw_list


#
# --- ARGS PARSER -------------------------------------------------------------
#
def cli(argv=None):
    # command line arguments
    parser = argparse.ArgumentParser(
        description="Calibration of astronomical images pipeline"
    )

    parser.add_argument(
        "listraw", help="File containing list of dates with raw data", type=str
    )
    parser.add_argument(
        "-d",
        "--display",
        help="Display cablibration master frames",
        action="store_true",
    )
    parser.add_argument(
        "-ps",
        "--plate_solve",
        help="Enable plate-solving of calibrated images",
        action="store_true",
    )
    parser.add_argument(
        "-sm",
        "--safe_mode",
        help="Recompute the pixel scale, image center and update gaia catalog for each images during plate-solving (safer but slower)",
        action="store_true",
    )
    parser.add_argument(
        "-n", "--nstars", help="Number of catalog stars to use", type=int, default=15
    )
    parser.add_argument(
        "--ncatalog",
        help="Number of brightest catalog stars used for the twirl blind solve "
        "(default: 30)",
        type=int,
        default=30,
    )
    parser.add_argument(
        "--threshold",
        help="Star-detection threshold used during plate-solving (default: 20)",
        type=int,
        default=20,
    )
    parser.add_argument(
        "--solver",
        help="Plate-solving backend: 'twirl' (default) or 'astrometry' "
        "(astrometry.net, more robust on dense fields; needs the 'astrometry' "
        "extra, Linux/macOS)",
        choices=["twirl", "astrometry"],
        default="twirl",
    )
    parser.add_argument(
        "--astrometry-cache",
        help="Directory for astrometry.net index files",
        type=str,
        default=None,
    )
    parser.add_argument(
        "--nmin",
        help="Minimum number of frames required to build a master (default: 5)",
        type=int,
        default=5,
    )
    parser.add_argument(
        "--max-master-age",
        help="Warn when a reused master calibration frame is older than this "
        "many days (default: 14)",
        type=float,
        default=MAX_MASTER_AGE_DAYS,
    )
    parser.add_argument(
        "--no-video",
        help="Skip making the MP4 of the calibrated images",
        action="store_true",
    )
    parser.add_argument(
        "--fps",
        help="Frames per second of the calibrated-images video (default: 5)",
        type=int,
        default=5,
    )
    parser.add_argument(
        "-i",
        "--interactive",
        help="Prompt to inspect/skip frames with an unreliable WCS during "
        "plate-solving (default: skip them automatically)",
        action="store_true",
    )
    parser.add_argument(
        "-t",
        "--telescopes",
        help="Path to a user telescope TOML config (overrides "
        "$PHOT_CALIB_TELESCOPES and ~/.config/phot_calib/observatories.toml)",
        type=str,
        default=None,
    )

    args = parser.parse_args(argv)

    dir_dataraw_list = read_listraw(args.listraw)

    failed = run_nights(
        dir_dataraw_list,
        display=args.display,
        plate_solve=args.plate_solve,
        safe_mode=args.safe_mode,
        nstars=args.nstars,
        ncatalog=args.ncatalog,
        threshold=args.threshold,
        interactive=args.interactive,
        telescopes_path=args.telescopes,
        nmin=args.nmin,
        max_master_age=args.max_master_age,
        video=not args.no_video,
        fps=args.fps,
        solver=args.solver,
        astrometry_cache=args.astrometry_cache,
    )
    # non-zero exit when any night failed, so wrapping scripts / CI can tell
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(cli())
