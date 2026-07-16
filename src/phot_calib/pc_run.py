"""PC_RUN - Calibration of astronomical images pipeline
            Rely on eloy (https://github.com/lgrcia/eloy) for the calibration.

Orchestration only: each stage is ``run_<stage>(ctx, rec)`` in
:mod:`phot_calib.steps`; :func:`main` chains them for one night (with the
``--from``/per-stage semantics and the manifest bookkeeping) and
:func:`run_nights` batches nights with failure isolation.

The historical ``pc_run`` console script is a thin alias of ``pc run``: its
legacy flags are translated to the unified CLI (``--set section.key=value``),
so the flag definitions live in one place (:mod:`phot_calib.cli`).

creation : FEB 2026
"""

import logging
import time
from datetime import timedelta
from pathlib import Path

from phot_calib import logs
from phot_calib.manifest import MANIFEST_NAME, Manifest, run_hash
from phot_calib.steps import (
    Context,
    Options,
    reload_calibrated,
    run_calibrate,
    run_ingest,
    run_masters,
    run_platesolve,
    run_report,
    run_trim,
)
from phot_calib.steps.masters import MAX_MASTER_AGE_DAYS

# Stages `--from` can start at; ingest and trim always re-run (they are cheap
# and rebuild the in-memory state the later stages need).
RESUMABLE_STAGES = ("masters", "calibrate", "platesolve", "report")
ALL_STAGES = ("ingest", "trim") + RESUMABLE_STAGES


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
    only_stage=None,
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
    only_stage : one of ALL_STAGES, optional
        Run exactly this stage (the ``pc <stage>`` subcommands): ingest and
        trim run first when the stage needs their state, calibrated frames
        are reloaded from the night table when a later stage needs them, and
        the other stage records in the manifest are left untouched.
    """
    t0 = time.monotonic()
    if from_stage is not None and from_stage not in RESUMABLE_STAGES:
        raise ValueError(f"from_stage must be one of {RESUMABLE_STAGES}, got {from_stage!r}")
    if only_stage is not None and only_stage not in ALL_STAGES:
        raise ValueError(f"only_stage must be one of {ALL_STAGES}, got {only_stage!r}")
    if only_stage == "platesolve":
        plate_solve = True  # `pc platesolve <night>` is an explicit request

    def wanted(stage):
        """Whether a resumable stage runs in this invocation."""
        if only_stage is not None:
            return stage == only_stage
        if from_stage is not None:
            return RESUMABLE_STAGES.index(stage) >= RESUMABLE_STAGES.index(from_stage)
        return True

    skip_reason = f"--from {from_stage}" if from_stage else f"pc {only_stage}"

    # guard the expected layout; a mislaid path would otherwise silently
    # create datacalib/datatrim trees somewhere surprising
    dir_dataraw = Path(dir_dataraw)
    if dir_dataraw.parent.name != "dataraw":
        raise ValueError(
            "Expected the night directory to sit in a 'dataraw' folder "
            f"(<observatory>/dataraw/<night>), got: {dir_dataraw}"
        )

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

    options = Options(
        display=display,
        plate_solve=plate_solve,
        safe_mode=safe_mode,
        nstars=nstars,
        ncatalog=ncatalog,
        threshold=threshold,
        interactive=interactive,
        telescopes_path=telescopes_path,
        nmin=nmin,
        max_master_age=max_master_age,
        video=video,
        fps=fps,
        solver=solver,
        astrometry_cache=astrometry_cache,
    )

    dir_datacalib = dir_dataraw.parents[1] / "datacalib" / dir_dataraw.name
    dir_datacalib.mkdir(parents=True, exist_ok=True)

    # start logs; run logs go next to the calibrated data so the raw data
    # directory stays pristine
    logger = logs.setup(dir_datacalib, verbosity=verbosity)

    manifest_path = dir_datacalib / MANIFEST_NAME
    if only_stage is not None:
        # a single-stage run updates its own record in place, leaving the
        # other stages' history untouched (the mophot per-step semantics)
        manifest = Manifest.load(manifest_path)
        manifest.data["night"] = manifest.data.get("night") or dir_dataraw.name
        manifest.data["config_hash"] = manifest.data.get("config_hash") or cfg_hash
    else:
        previous = Manifest.load(manifest_path)
        if not force and from_stage is None and previous.is_fresh(cfg_hash, stages_wanted):
            logger.info(
                f"Night {dir_dataraw.name} is up to date ({manifest_path}); use --force to redo"
            )
            return
        manifest = Manifest(manifest_path, night=dir_dataraw.name, config_hash=cfg_hash)

    ctx = Context.for_night(dir_dataraw, options, manifest)

    # --- ingest + trim: always run, they rebuild the in-memory state --------
    with manifest.stage("ingest") as rec:
        run_ingest(ctx, rec)
    if only_stage == "ingest":
        return

    with manifest.stage("trim") as rec:
        run_trim(ctx, rec)
    if only_stage == "trim":
        return

    # --- masters -------------------------------------------------------------
    if not wanted("masters"):
        if from_stage is not None:
            logger.info(f"Skipping master calibrations ({skip_reason})")
            manifest.mark_skipped("masters", skip_reason)
    else:
        with manifest.stage("masters") as rec:
            run_masters(ctx, rec)

    # --- calibrate -------------------------------------------------------------
    # a skipped calibrate reloads its products from the night table when a
    # later stage (or the historical --from robustness) needs them; a missing
    # table falls back to running the stage anyway, as before
    reloaded = None
    needs_files = only_stage == "platesolve" or from_stage is not None
    if not wanted("calibrate") and needs_files:
        reloaded = reload_calibrated(ctx.tprod_path)
        if reloaded is None:
            logger.warning(
                f"{skip_reason}: no previous night table at {ctx.tprod_path}; "
                "running the calibrate stage anyway"
            )
    if reloaded is not None:
        ctx.files_calib_list = reloaded
        logger.info(
            f"Skipping calibration ({skip_reason}): reusing "
            f"{sum(len(fc) for fc in reloaded)} calibrated frames from {ctx.tprod_path}"
        )
        if from_stage is not None:
            manifest.mark_skipped("calibrate", skip_reason)
    elif wanted("calibrate") or needs_files:
        with manifest.stage("calibrate") as rec:
            run_calibrate(ctx, rec)

    # --- plate-solving ---------------------------------------------------------
    if plate_solve and not wanted("platesolve"):
        if from_stage is not None:
            logger.info(f"Skipping plate-solving ({skip_reason})")
            manifest.mark_skipped("platesolve", skip_reason)
    elif plate_solve:
        with manifest.stage("platesolve") as rec:
            run_platesolve(ctx, rec)
    if only_stage == "platesolve":
        return

    # --- report ------------------------------------------------------------------
    if wanted("report"):
        with manifest.stage("report") as rec:
            run_report(ctx, rec)

    # per-night summary
    n_frames = sum(len(fc) for fc in ctx.files_calib_list)
    n_ok = sum(1 for fc in ctx.files_calib_list if fc)
    elapsed = timedelta(seconds=round(time.monotonic() - t0))
    logger.info(
        f"Night {ctx.date_obs} done: {n_frames} frames calibrated "
        f"({n_ok}/{len(ctx.files_calib_list)} filter/binning groups), elapsed {elapsed}"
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
            f"{len(failed)}/{len(dir_dataraw_list)} night(s) failed: {', '.join(failed)}"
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
# --- LEGACY CLI (pc_run) ------------------------------------------------------
#

# legacy value flags -> the config key the unified CLI sets
_LEGACY_SETS = {
    "--nstars": "platesolve.nstars",
    "-n": "platesolve.nstars",
    "--ncatalog": "platesolve.ncatalog",
    "--threshold": "platesolve.threshold",
    "--solver": "platesolve.solver",
    "--astrometry-cache": "platesolve.astrometry_cache",
    "--nmin": "masters.nmin",
    "--max-master-age": "masters.max_master_age",
    "--fps": "report.fps",
}
# legacy toggles -> unified CLI arguments
_LEGACY_FLAGS = {
    "-d": ["-d"],
    "--display": ["-d"],
    "-ps": ["-ps"],
    "--plate_solve": ["-ps"],
    "-i": ["-i"],
    "--interactive": ["-i"],
    "--no-video": ["--no-video"],
    "-sm": ["--set", "platesolve.safe_mode=true"],
    "--safe_mode": ["--set", "platesolve.safe_mode=true"],
}


def cli(argv=None):
    """The historical ``pc_run`` command, as a thin alias of ``pc run``.

    Every legacy flag is translated to the unified CLI (value flags become
    ``--set section.key=value``), so the flag definitions and the run
    behaviour live in one place (:mod:`phot_calib.cli`). Note that like
    ``pc run``, this now also picks up a ``pc_calib.toml`` sitting next to
    the target (explicit flags still win over it).
    """
    import sys

    from phot_calib import cli as unified

    args = list(sys.argv[1:] if argv is None else argv)
    out = ["run"]
    positionals = []
    i = 0
    while i < len(args):
        arg = args[i]
        if arg in _LEGACY_FLAGS:
            out += _LEGACY_FLAGS[arg]
        elif arg in _LEGACY_SETS:
            if i + 1 >= len(args):
                print(f"pc_run: {arg} expects a value", file=sys.stderr)
                return 2
            out += ["--set", f"{_LEGACY_SETS[arg]}={args[i + 1]}"]
            i += 1
        elif arg.startswith("--") and "=" in arg:
            head, _, value = arg.partition("=")
            if head in _LEGACY_SETS:
                out += ["--set", f"{_LEGACY_SETS[head]}={value}"]
            else:
                out.append(arg)  # -t=..., or unknown: let the parser complain
        elif arg in ("-t", "--telescopes"):
            if i + 1 >= len(args):
                print(f"pc_run: {arg} expects a value", file=sys.stderr)
                return 2
            out += ["-t", args[i + 1]]
            i += 1
        elif arg in ("-h", "--help"):
            print(
                "pc_run is an alias of 'pc run'; legacy flags are translated "
                "(e.g. --nmin N -> --set masters.nmin=N). Full help:\n"
            )
            return unified.main(["run", "--help"])
        else:
            positionals.append(arg)
        i += 1
    return unified.main(out + positionals)


if __name__ == "__main__":
    raise SystemExit(cli())
