"""Visualisation: the night video of calibrated frames (DESIGN.md §4.6).

Reads only files and the night table — no pipeline state — so it can be
re-rendered independently of the calibration stages.
"""

import io
import logging

import imageio.v2 as imageio
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
from eloy import viz
from tqdm.auto import tqdm

from phot_calib.naming import format_target_name

logger = logging.getLogger(__name__)


def _compass(ax, wcs, w, h):
    """Orientation key in the lower-right: the image pixel axes (x, y in
    white) and the celestial North/East (gold), the latter from the WCS
    (N = position angle 0, E = 90, i.e. East of North). All four share an
    origin and are drawn in data (= pixel) coordinates."""
    ox, oy = 0.92 * w, 0.08 * h
    L = 0.05 * min(w, h)
    arrows = [((1.0, 0.0), "x", "white", 1.0), ((0.0, 1.0), "y", "white", 1.0)]
    try:
        c0 = wcs.pixel_to_world(ox, oy)
        pn = wcs.world_to_pixel(c0.directional_offset_by(0 * u.deg, 30 * u.arcsec))
        pe = wcs.world_to_pixel(c0.directional_offset_by(90 * u.deg, 30 * u.arcsec))
        nv = np.array([pn[0] - ox, pn[1] - oy])
        nv /= np.hypot(*nv) or 1.0
        ev = np.array([pe[0] - ox, pe[1] - oy])
        ev /= np.hypot(*ev) or 1.0
        arrows += [
            ((nv[0], nv[1]), "N", "gold", 0.8),
            ((ev[0], ev[1]), "E", "gold", 0.8),
        ]
    except Exception:
        pass  # no/invalid WCS -> pixel axes only
    for (dx, dy), lab, col, fl in arrows:
        ax.annotate(
            "",
            xy=(ox + fl * L * dx, oy + fl * L * dy),
            xytext=(ox, oy),
            arrowprops=dict(arrowstyle="-|>", color=col, lw=1.4, shrinkA=0, shrinkB=0),
            zorder=6,
        )
        ax.text(
            ox + 1.32 * fl * L * dx,
            oy + 1.32 * fl * L * dy,
            lab,
            color=col,
            fontsize=8,
            ha="center",
            va="center",
            fontweight="bold",
            zorder=6,
        )


def make_video(t, obsparam, date_obs, dir_datacalib, fps=5):
    """Write an MP4 of the frames in ``t``, one video frame per image.

    The matplotlib figure is created once and updated per frame
    (``set_data``/``set_text``), which is much faster than rebuilding it
    for every image.
    """
    outname = f"{obsparam['observatory_abbrv']}_{date_obs}.mp4"
    writer = imageio.get_writer(
        dir_datacalib / outname, mode="I", fps=fps, format="FFMPEG"
    )

    figsize = (10, 12 * t["naxis2"][0] / t["naxis1"][0])  # maintain aspect ratio
    fig, ax = plt.subplots(figsize=figsize)
    im = txt_stamp = None
    try:
        for i, row in enumerate(tqdm(t)):
            with fits.open(row["filename"], memmap=False) as hdul:
                data = hdul[0].data
                header = hdul[0].header
            h, w = data.shape
            wcs = WCS(header)
            scaled = viz.z_scale(data)
            stamp = f"{i + 1}/{len(t)} : {header[obsparam['date_obs']]}"

            if im is None or scaled.shape != im.get_array().shape:
                # first frame, or image size changed (e.g. another binning)
                ax.clear()
                im = ax.imshow(scaled, cmap="Greys_r", origin="lower", vmin=0, vmax=1)
                txt_stamp = ax.annotate(
                    stamp,
                    xy=(0, 1),
                    ha="left",
                    va="top",
                    xycoords="axes fraction",
                    xytext=(+1, -1),
                    textcoords="offset points",
                    fontsize=10,
                    color="white",
                )
                fig.tight_layout()
            else:
                im.set_data(scaled)
                txt_stamp.set_text(stamp)

            _compass(ax, wcs, w, h)

            ax.set_title(
                f"{obsparam['observatory_name']} ({obsparam['observatory_code']}) - {format_target_name(row['object'])} - {row['filter']}"
            )

            buf = io.BytesIO()
            fig.savefig(buf)
            writer.append_data(imageio.imread(buf))
    finally:
        plt.close(fig)
        writer.close()

    return dir_datacalib / outname
