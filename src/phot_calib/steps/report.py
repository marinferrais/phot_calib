"""Stage 6 — report: calibrated-data log + the night MP4 (DESIGN.md §4.6)."""

import logging

from phot_calib.fits_log import NoFramesError, fits_log
from phot_calib.viz import make_video

logger = logging.getLogger(__name__)


def run_report(ctx, rec):
    """Log the calibrated tree into the year log and render the night video."""
    try:
        tcalib, logfile_sci, _, _ = fits_log(
            ctx.dir_datacalib, telescopes_path=ctx.options.telescopes_path
        )
    # only the benign "nothing to log" case is skipped; a real inconsistency
    # in the calibrated tree (mixed telescopes/dates, also a ValueError)
    # propagates and marks the stage failed
    except NoFramesError:
        logger.warning(
            f"No calibrated data found in {ctx.dir_datacalib}: "
            "skipping calibrated data log and video"
        )
        tcalib = None
    video_made = False
    if tcalib is not None:
        logger.info(f"Calibrated data logged in {logfile_sci}")

        # make video of the calibrated science images (not the master
        # frames, which live in the same directory)
        tlights = tcalib[tcalib["type"] == "LIGHT"]
        if not ctx.options.video:
            logger.info("Video disabled (--no-video)")
        elif len(tlights) == 0:
            logger.warning("No calibrated science frame: skipping video")
        else:
            logger.info("Making video of calibrated images")
            video_out = make_video(
                tlights, ctx.obsparam, ctx.date_obs, ctx.dir_datacalib, fps=ctx.options.fps
            )
            logger.info(f"Video saved at {video_out}")
            video_made = True
    rec["metrics"] = {"video": video_made}
