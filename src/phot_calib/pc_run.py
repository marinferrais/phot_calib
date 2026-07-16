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
from astropy.io import ascii, fits
from astropy.table import Table

# pipeline-specific imports
from phot_calib import logs
from phot_calib.fits_log import NoFramesError, fits_log
from phot_calib.fits_platesolve import fits_platesolve
from phot_calib.fits_trim import fits_trim
from phot_calib.manifest import MANIFEST_NAME, Manifest, run_hash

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
from phot_calib.viz import make_video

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


# Stages `--from` can start at; ingest and trim always re-run (they are cheap
# and rebuild the in-memory state the later stages need).
RESUMABLE_STAGES = ("masters", "calibrate", "platesolve", "report")


def _reload_calibrated(tprod_path):
    """Rebuild the per-group calibrated-file lists from a previous run's night
    table (its ``file_calib`` column), or None when no usable table exists."""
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
    force=False,
    from_stage=None,
):
    """Process one night: log, trim, build masters, calibrate, video.

    Every stage is recorded in ``datacalib/<night>/manifest.json`` (status,
    duration, metrics, warnings); a night whose manifest is already ``done``
    under the same configuration is skipped unless ``force``.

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
    force : bool, optional
        Re-run even when the manifest says the night is up to date.
    from_stage : {"masters", "calibrate", "platesolve", "report"}, optional
        Skip the expensive stages before this one, reusing their products
        from disk (ingest and trim always run; they are cheap and rebuild
        the in-memory state).
    """
    t0 = time.monotonic()
    if from_stage is not None and from_stage not in RESUMABLE_STAGES:
        raise ValueError(
            f"from_stage must be one of {RESUMABLE_STAGES}, got {from_stage!r}"
        )

    def skipped_by_from(stage):
        return from_stage is not None and RESUMABLE_STAGES.index(
            stage
        ) < RESUMABLE_STAGES.index(from_stage)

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

    # hash of the pipeline-affecting knobs: a re-run with different settings
    # is never mistaken for an up-to-date night
    cfg_hash = run_hash(
        dict(
            plate_solve=plate_solve,
            safe_mode=safe_mode,
            nstars=nstars,
            ncatalog=ncatalog,
            threshold=threshold,
            nmin=nmin,
            max_master_age=max_master_age,
            video=video,
            fps=fps,
            solver=solver,
            astrometry_cache=astrometry_cache,
            telescopes=str(telescopes_path),
        )
    )
    stages_wanted = ["ingest", "trim", "masters", "calibrate"]
    if plate_solve:
        stages_wanted.append("platesolve")
    stages_wanted.append("report")

    manifest_path = dir_datacalib / MANIFEST_NAME
    previous = Manifest.load(manifest_path)
    if not force and from_stage is None and previous.is_fresh(cfg_hash, stages_wanted):
        logger.info(
            f"Night {dir_dataraw.name} is up to date ({manifest_path}); "
            "use --force to redo"
        )
        return
    manifest = Manifest(manifest_path, night=dir_dataraw.name, config_hash=cfg_hash)

    # --- ingest: raw-data log + telescope parameters ---------------------
    with manifest.stage("ingest") as rec:
        traw, logfile_raw, obsparam, date_obs = fits_log(
            dir_dataraw, telescopes_path=telescopes_path
        )
        manifest.data["observatory"] = obsparam["observatory_abbrv"]
        logger.info(f"Processing data in {dir_dataraw}")
        logger.info(f"Raw data logged in {logfile_raw}")
        logger.info(f"Date of observation: {date_obs}")
        logger.info(f"Observatory: {obsparam['observatory_name']}")
        logger.info(f"Telescope: {obsparam['telescope']}")
        logger.info(f"Instrument: {obsparam['instrument']}")
        logger.info(f"Found {len(traw)} fits files in {dir_dataraw}")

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

    # --- trim: overscan copies; raw data is never modified ---------------
    # traw keeps the raw filenames and gains a file_trimmed column (object
    # dtype: a fixed-width string column would silently truncate the longer
    # datatrim paths); the pixel stages work on the trimmed geometry.
    with manifest.stage("trim") as rec:
        traw["file_trimmed"] = traw["filename"].astype(object)
        naxis1_work = np.asarray(traw["naxis1"]).copy()
        naxis2_work = np.asarray(traw["naxis2"]).copy()
        dir_datatrim = dir_dataraw.parent.parent / "datatrim" / dir_dataraw.name
        n_trimmed = 0
        for binning in set(traw["bin"]):
            trim_key = f"trimB{binning}"
            if trim_key not in obsparam.keys():
                continue
            trim = obsparam[trim_key]
            for i in np.where(traw["bin"] == binning)[0]:
                trimmed = fits_trim(traw["filename"][i], trim, outdir=dir_datatrim)
                traw["file_trimmed"][i] = str(trimmed)
                # keep image sizes in sync for shape-aware master matching
                hdr = fits.getheader(trimmed)
                naxis1_work[i] = hdr["NAXIS1"]
                naxis2_work[i] = hdr["NAXIS2"]
                n_trimmed += 1
            logger.info(f"Files B{binning} trimmed by {trim} -> {dir_datatrim}")
        rec["metrics"] = {"n_trimmed": n_trimmed}

    # working table for the pixel stages: effective (trimmed) files + sizes
    twork = traw.copy()
    twork["filename"] = traw["file_trimmed"].astype(object)
    twork["naxis1"] = naxis1_work
    twork["naxis2"] = naxis2_work

    # get master calibs log file (a legacy .log is migrated on first use)
    logfile_mcalibs = f"{obsparam['observatory_abbrv']}_mcalibs.ecsv"
    logfile_mcalibs = dir_dataraw.parents[1] / "datacalib" / logfile_mcalibs

    # --- masters ----------------------------------------------------------
    if skipped_by_from("masters"):
        logger.info(f"Skipping master calibrations (--from {from_stage})")
        manifest.mark_skipped("masters", f"--from {from_stage}")
    else:
        with manifest.stage("masters"):
            if len(twork[twork["type"] != "LIGHT"]) == 0:
                logger.info("No calibration frame to process")
            else:
                for binning in set(twork["bin"]):
                    twork_b = twork[twork["bin"] == binning]
                    logger.info(f"Building B{binning} master calibrations...")
                    make_mcalibs(
                        twork_b,
                        obsparam,
                        logfile_mcalibs,
                        dir_datacalib,
                        nmin=nmin,
                        display=display,
                        max_age_days=max_master_age,
                    )
                logger.info(
                    f"Master calibrations built and logged to {logfile_mcalibs}"
                )

    # --- calibrate: one subfolder per target and filter --------------------
    # calibrated frames are grouped as
    # datacalib/<night>/<target>_<abbrv>_<date>_<filter>/ (masters stay in the
    # night root). The night table gains file_calib and is persisted as the
    # machine-readable per-frame record of the run.
    obs_root = dir_dataraw.parents[1]
    tprod_path = dir_datacalib / f"{obsparam['observatory_abbrv']}_{date_obs}.ecsv"
    traw["file_calib"] = np.array([""] * len(traw), dtype=object)
    files_calib_list = []
    reloaded = None
    if skipped_by_from("calibrate"):
        reloaded = _reload_calibrated(tprod_path)
        if reloaded is None:
            logger.warning(
                f"--from {from_stage}: no previous night table at {tprod_path}; "
                "running the calibrate stage anyway"
            )
    if reloaded is not None:
        files_calib_list = reloaded
        logger.info(
            f"Skipping calibration (--from {from_stage}): reusing "
            f"{sum(len(fc) for fc in reloaded)} calibrated frames from {tprod_path}"
        )
        manifest.mark_skipped("calibrate", f"--from {from_stage}")
    else:
        with manifest.stage("calibrate") as rec:
            rec["groups"] = []
            sci_mask = np.asarray(twork["type"] == "LIGHT")
            for binning in set(twork["bin"][sci_mask]):
                bin_mask = sci_mask & (twork["bin"] == binning)
                for filter in set(twork["filter"][bin_mask]):
                    filt_mask = bin_mask & (twork["filter"] == filter)
                    for obj in set(twork["object"][filt_mask]):
                        sel = np.where(filt_mask & (twork["object"] == obj))[0]
                        target = target_dirname(obj)
                        subdir = dir_datacalib / (
                            f"{target}_{obsparam['observatory_abbrv']}"
                            f"_{date_obs}_{filter}"
                        )
                        logger.info(
                            f"Building calibrated images {target} {filter} - "
                            f"B{binning} -> {subdir.name}"
                        )
                        with logs.capture_warnings() as group_warnings:
                            files_calib = calibration_sequence(
                                twork[sel],
                                obsparam,
                                logfile_mcalibs,
                                subdir,
                                max_age_days=max_master_age,
                            )
                        files_calib_list.append(files_calib)
                        for i, f in zip(sel, files_calib):
                            traw["file_calib"][i] = str(f)
                        rec["groups"].append(
                            {
                                "group": f"{target}/{filter}/B{binning}",
                                "n_frames": len(files_calib),
                                "skipped": None
                                if files_calib
                                else ("; ".join(group_warnings) or "no master set"),
                            }
                        )
            rec["metrics"] = {
                "n_frames": int(sum(len(fc) for fc in files_calib_list)),
                "n_groups_ok": int(sum(1 for fc in files_calib_list if fc)),
                "n_groups": len(files_calib_list),
            }
            logger.info(f"Image calibration done in {dir_datacalib}")

        # persist the night table (paths relative to the observatory root so
        # the tree stays portable; empty file_calib = frame not calibrated)
        tprod = traw.copy()
        for col in ("filename", "file_trimmed", "file_calib"):
            tprod[col] = [
                _relativize_paths([p], obs_root)[0] if str(p).strip() else ""
                for p in tprod[col]
            ]
        tprod.write(tprod_path, format="ascii.ecsv", overwrite=True)
        logger.info(f"Night table written to {tprod_path}")

    # --- plate-solving ------------------------------------------------------
    if plate_solve and skipped_by_from("platesolve"):
        logger.info(f"Skipping plate-solving (--from {from_stage})")
        manifest.mark_skipped("platesolve", f"--from {from_stage}")
    elif plate_solve:
        with manifest.stage("platesolve") as rec:
            logger.info("Plate-solving calibrated images...")
            qc_rows = []
            for files in files_calib_list:
                qc_rows += fits_platesolve(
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
            if qc_rows:
                tqc = Table(rows=qc_rows)
                tqc.write(
                    dir_datacalib / "platesolve.ecsv",
                    format="ascii.ecsv",
                    overwrite=True,
                )
            n_solved = sum(1 for r in qc_rows if r["solved"])
            rec["metrics"] = {
                "n_frames": len(qc_rows),
                "n_solved": int(n_solved),
                "n_refined": int(
                    sum(1 for r in qc_rows if r["solved"] and r["method"] == "refined")
                ),
                "n_skipped": int(len(qc_rows) - n_solved),
            }
            logger.info(
                f"Plate-solving done; per-frame QC in {dir_datacalib / 'platesolve.ecsv'}"
            )

    # --- report: calibrated-data log + night video --------------------------
    with manifest.stage("report") as rec:
        try:
            tcalib, logfile_sci, _, _ = fits_log(
                dir_datacalib, telescopes_path=telescopes_path
            )
        # only the benign "nothing to log" case is skipped; a real
        # inconsistency in the calibrated tree (mixed telescopes/dates, also a
        # ValueError) propagates and marks the stage failed
        except NoFramesError:
            logger.warning(
                f"No calibrated data found in {dir_datacalib}: "
                "skipping calibrated data log and video"
            )
            tcalib = None
        video_made = False
        if tcalib is not None:
            logger.info(f"Calibrated data logged in {logfile_sci}")

            # make video of the calibrated science images (not the master
            # frames, which live in the same directory)
            tlights = tcalib[tcalib["type"] == "LIGHT"]
            if not video:
                logger.info("Video disabled (--no-video)")
            elif len(tlights) == 0:
                logger.warning("No calibrated science frame: skipping video")
            else:
                logger.info("Making video of calibrated images")
                video_out = make_video(
                    tlights, obsparam, date_obs, dir_datacalib, fps=fps
                )
                logger.info(f"Video saved at {video_out}")
                video_made = True
        rec["metrics"] = {"video": video_made}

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
    with open(listraw) as f:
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
        help="Display calibration master frames",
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
