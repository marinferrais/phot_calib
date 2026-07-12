#!/usr/bin/env -S uv run --script

"""PC_RUN - Calibration of astronomical images pipeline
            Rely on eloy (https://github.com/lgrcia/eloy) for the calibration.

creation : FEB 2026
"""

#
# --- IMPORTS -----------------------------------------------------------------
#

# Command line arguments parser
import argparse

import logging
import time
from datetime import datetime, timedelta
from pathlib import Path
from tqdm.auto import tqdm
import numpy as np

from astropy.io import fits, ascii
from astropy.table import Table, unique
from astropy.time import Time
from astropy import units as u
from astropy.wcs import WCS
import warnings
from astropy.wcs import FITSFixedWarning

# eloy
from eloy import calibration, viz

# plot and videos
import matplotlib.pyplot as plt
import imageio.v2 as imageio
import io

# pipeline-specific imports
from phot_calib.fits_trim import fits_trim
from phot_calib.fits_log import fits_log
from phot_calib.fits_platesolve import fits_platesolve
from phot_calib.telescopes import normalize_imagetyp

# target-name resolution lives in one module (phot_calib.naming); re-exported
# here so existing callers/tests can keep using pc_run.target_dirname etc.
from phot_calib.naming import (  # noqa: F401
    format_target_name,
    is_comet,
    resolve_target,
    target_dirname,
)

# module logger; handlers are attached to the "phot_calib" package logger by
# setup_logger(), so messages from all phot_calib.* modules are captured.
# When the file is executed as a script (__name__ == "__main__") fall back to
# the package-qualified name, otherwise these records never reach the handlers.
logger = logging.getLogger("phot_calib.pc_run" if __name__ == "__main__" else __name__)

# Warn when the nearest reusable master calibration frame is older than this
# many days relative to the science frames being calibrated.
MAX_MASTER_AGE_DAYS = 14

#
# --- FUNCTIONS ---------------------------------------------------------------
#


class TqdmLoggingHandler(logging.Handler):
    """Logging handler that routes records through ``tqdm.write`` so console
    output does not clash with active tqdm progress bars."""

    def emit(self, record):
        try:
            tqdm.write(self.format(record))
            self.flush()
        except Exception:
            self.handleError(record)


def setup_logger(log_dir: Path, name: str = "phot_calib"):
    """
    Configure the package logger to log to both console and a timestamped file.

    Handlers are attached to the ``phot_calib`` package logger so that messages
    emitted by any submodule (fits_log, fits_trim, fits_platesolve, ...) through
    ``logging.getLogger(__name__)`` propagate up and land in the same log file.
    """
    # harmless per-file datfix/unitfix notices would otherwise flood the console;
    # set here (a run entry point) rather than at import so importing the package
    # as a library leaves global warning state untouched.
    warnings.simplefilter("ignore", FITSFixedWarning)

    pkg_logger = logging.getLogger(name)
    pkg_logger.setLevel(logging.INFO)

    # Remove existing handlers (avoid duplicates across nights / repeated calls)
    for h in pkg_logger.handlers[:]:
        pkg_logger.removeHandler(h)
        h.close()

    # Create log directory if needed
    log_dir.mkdir(parents=True, exist_ok=True)

    # Build timestamped filename (seconds precision is enough)
    timestamp = datetime.now().strftime("%Y-%m-%dT%H-%M-%S")
    logfile = log_dir / f"{timestamp}.log"

    # Handlers: file (plain) + console (tqdm-aware)
    file_handler = logging.FileHandler(logfile)
    console_handler = TqdmLoggingHandler()

    file_handler.setLevel(logging.INFO)
    console_handler.setLevel(logging.INFO)

    # Formatter
    formatter = logging.Formatter("%(asctime)s - %(levelname)s: %(message)s")
    file_handler.setFormatter(formatter)
    console_handler.setFormatter(formatter)

    # Attach handlers
    pkg_logger.addHandler(file_handler)
    pkg_logger.addHandler(console_handler)

    pkg_logger.info(f"Logging started -> {logfile}")

    return pkg_logger


def edit_header(header, n=None, mbias_file=None, mdark_file=None, mflat_file=None):
    """Normalize IMAGETYP and stamp combine/provenance keywords.

    ``n`` sets NCOMBINE; each ``m*_file`` records the master used in the
    ZEROCOR / DARKCOR / FLATCOR keywords.
    """
    header["IMAGETYP"] = normalize_imagetyp(header["IMAGETYP"])
    if n:
        header["NCOMBINE"] = n
    if mbias_file:
        header["ZEROCOR"] = f"Master bias is {mbias_file}"
    if mdark_file:
        header["DARKCOR"] = f"Master dark is {mdark_file}"
    if mflat_file:
        header["FLATCOR"] = f"Master flat is {mflat_file}"
    return header


def update_mcalibs(t, file, header, obsparam):
    date_obs = header[obsparam["date_obs"]]
    jd_obs = Time(date_obs, format="isot").jd
    binning = header[obsparam["binning"][0]]
    typ = normalize_imagetyp(header[obsparam["image_type"]])
    if typ == "FLAT":
        filter = header[obsparam["filter"]]
    else:
        filter = ""
    ccdtemp = header[obsparam["ccd_temp"]]
    naxis1 = header["NAXIS1"]
    naxis2 = header["NAXIS2"]
    new_row = [
        str(file),
        date_obs,
        jd_obs,
        binning,
        typ,
        filter,
        ccdtemp,
        naxis1,
        naxis2,
    ]
    # reconcile the readoutm column with the current telescope config, so a
    # config change after the log was created cannot break add_row
    if "readoutm" in obsparam.keys():
        if "readoutm" not in t.colnames:
            logger.warning(
                "Master log has no 'readoutm' column but the telescope config "
                "defines one: adding it with blank values for existing rows"
            )
            t["readoutm"] = np.full(len(t), "", dtype="U10")
        new_row.append(header.get(obsparam["readoutm"], ""))
    elif "readoutm" in t.colnames:
        # config no longer defines readoutm: keep the column, store blank
        new_row.append("")
    t.add_row(new_row)
    t = unique(t, keys=("filename", "jd_obs"))
    t.sort("jd_obs")
    return t


def _absolutize_paths(paths, root):
    """Resolve stored (relative) master paths against the log's own directory.
    Absolute paths (legacy logs) are kept unchanged."""
    out = []
    for p in paths:
        pp = Path(str(p))
        out.append(str(pp if pp.is_absolute() else root / pp))
    return out


def _relativize_paths(paths, root):
    """Store master paths relative to the datacalib root when they live under
    it (POSIX separators, so a log written on Windows still reads on Linux);
    paths outside the tree are stored absolute."""
    out = []
    for p in paths:
        pp = Path(str(p))
        try:
            out.append(pp.relative_to(root).as_posix())
        except ValueError:
            out.append(str(pp))
    return out


def read_mcalibs(logfile_mcalibs):
    """Read the master-calibration log, or None if none exists yet.

    The log is stored as ECSV (dtypes and empty values round-trip exactly).
    A legacy RST ``.log`` from older pipeline versions is read transparently
    and migrated to ECSV the next time the log is written.

    Master paths are stored relative to the log's directory (the datacalib
    root) so the data tree can move between machines/OSes; they are resolved
    back to absolute paths here. Legacy absolute paths are kept as-is and
    rewritten as relative the next time the log is saved.
    """
    logfile_mcalibs = Path(logfile_mcalibs)
    if logfile_mcalibs.is_file():
        fmt = "ecsv" if logfile_mcalibs.suffix == ".ecsv" else "rst"
        t = ascii.read(logfile_mcalibs, format=fmt)
    else:
        legacy = logfile_mcalibs.with_suffix(".log")
        if not legacy.is_file():
            return None
        t = ascii.read(legacy, format="rst")
    # resolve stored paths against the log's location; sizes the string column
    # to the data (no fixed U200 that would truncate a deep path)
    t["filename"] = _absolutize_paths(t["filename"], logfile_mcalibs.parent)
    # repair what RST cannot preserve; harmless no-ops on ECSV logs
    t["filter"] = t["filter"].astype(str)
    if hasattr(t["filter"], "filled"):
        t["filter"] = t["filter"].filled("")
    return t


def get_mcalib(
    t,
    typ,
    binning,
    date_obs,
    filter=None,
    readoutm=None,
    naxis=None,
    max_age_days=MAX_MASTER_AGE_DAYS,
):
    """Return the nearest-in-time master frame of the requested kind, or None.

    Parameters
    ----------
    naxis : tuple of int, optional
        (naxis1, naxis2) of the science frames; candidates with a different
        image size are rejected (e.g. masters built with another trim).
    """
    label = f"B{binning}" + (f", {filter}" if filter else "")
    t_sel = t[(t["type"] == typ) & (t["bin"] == binning)]
    if filter is not None:
        t_sel = t_sel[t_sel["filter"] == filter]
    if readoutm is not None and "readoutm" in t_sel.colnames:
        t_sel = t_sel[t_sel["readoutm"] == readoutm]
    if naxis is not None and "naxis1" in t_sel.colnames and len(t_sel) > 0:
        shape_ok = (t_sel["naxis1"] == naxis[0]) & (t_sel["naxis2"] == naxis[1])
        if not shape_ok.any():
            logger.warning(
                f"Master {typ} ({label}) candidates exist but none match the "
                f"science frame size {naxis[0]}x{naxis[1]}"
            )
            return None
        t_sel = t_sel[shape_ok]
    if len(t_sel) == 0:
        return None
    # Find the closest calibration file in time; skip logged masters that no
    # longer exist on disk and fall through to the next-nearest one
    t_sel["time_diff"] = abs(t_sel["jd_obs"] - Time(date_obs, format="isot").jd)
    t_sel.sort("time_diff")
    for row in t_sel:
        selected = row["filename"]
        age = float(row["time_diff"])
        if Path(selected).is_file():
            break
        logger.warning(
            f"Master {typ} ({label}) listed in the log is missing on disk, "
            f"trying the next-nearest one: {selected}"
        )
    else:
        logger.warning(f"All master {typ} ({label}) candidates are missing on disk")
        return None
    if age > max_age_days:
        logger.warning(
            f"Nearest master {typ} ({label}) is {age:.0f} days from the "
            f"science frames: {selected}"
        )
    else:
        logger.info(
            f"Using master {typ} ({label}): {selected} "
            f"({age:.1f} d from science frames)"
        )
    return selected


def make_mcalibs(
    traw,
    obsparam,
    logfile_mcalibs,
    dir_datacalib,
    nmin=5,
    display=False,
    max_age_days=MAX_MASTER_AGE_DAYS,
):
    """Build the master bias/dark/flat frames for one binning mode.

    Parameters
    ----------
    traw : Table, required
        Raw-data log restricted to a single binning mode (all image types and
        filters of that binning).
    nmin : int, optional
        Minimum number of frames required to build a master; below that the
        nearest master from ``logfile_mcalibs`` is reused instead.
    max_age_days : float, optional
        Warn when a reused master is further than this from the science frames.

    Returns
    -------
    Table
        The updated master-calibration log table.
    """
    mbias = mdark = mflat = None
    mbias_file = mdark_file = None

    binning = traw["bin"][0]
    date_obs = traw["date_obs"][0].split("T")[0]
    if "readoutm" in traw.colnames:
        readoutm = traw["readoutm"][0]
    else:
        readoutm = None
    # (trimmed) image size, for shape-aware master frame reuse
    naxis = (traw["naxis1"][0], traw["naxis2"][0])

    def _fun_load(file):
        # eloy's default loader leaves FITS handles open (file locks on Windows)
        return fits.getdata(file, memmap=False)

    def _fun_exp(file):
        # eloy's default reads the literal EXPTIME keyword; honor the
        # telescope-specific exposure time keyword instead
        return fits.getheader(file)[obsparam["exptime"]]

    # get master calibs table
    tmcalib = read_mcalibs(logfile_mcalibs)
    if tmcalib is None:
        col_names = [
            "filename",
            "date_obs",
            "jd_obs",
            "bin",
            "type",
            "filter",
            "ccd_temp",
            "naxis1",
            "naxis2",
        ]
        dtypes = [
            "U200",
            "U30",
            "float64",
            "int64",
            "U10",
            "U10",
            "float64",
            "int64",
            "int64",
        ]
        if "readoutm" in obsparam.keys():
            col_names.append("readoutm")
            dtypes.append("U10")
        tmcalib = Table(names=col_names, dtype=dtypes)

    # get list of bias and dark files
    bias = traw[traw["type"] == "BIAS"]["filename"]
    darks = traw[traw["type"] == "DARK"]["filename"]

    # bias
    new_bias = False
    if len(bias) >= nmin:
        mbias = calibration.master_bias(files=bias, fun_load=_fun_load)
        header = fits.getheader(bias[0])
        header = edit_header(header, n=len(bias))
        mbias_file = dir_datacalib / f"mbias_B{binning}.fits"
        mbias = mbias.astype(np.float32)  # convert to float32
        fits.writeto(mbias_file, mbias, header, overwrite=True)
        tmcalib = update_mcalibs(tmcalib, mbias_file, header, obsparam)
        new_bias = True
        logger.info(
            f"Created master BIAS (B{binning}) from {len(bias)} frames -> {mbias_file}"
        )
    elif len(tmcalib[tmcalib["type"] == "BIAS"]) > 0:
        mbias_file = get_mcalib(
            tmcalib,
            "BIAS",
            binning,
            date_obs,
            readoutm=readoutm,
            naxis=naxis,
            max_age_days=max_age_days,
        )
        if mbias_file is not None:
            mbias = fits.getdata(mbias_file)

    # dark
    new_dark = False
    if (len(darks) >= nmin) and (mbias_file is not None):
        # mbias_file is not None guarantees mbias was loaded above
        mdark = calibration.master_dark(
            files=darks, bias=mbias, fun_load=_fun_load, fun_exp=_fun_exp
        )
        header = fits.getheader(darks[0])
        header = edit_header(header, n=len(darks), mbias_file=mbias_file)
        header["BUNIT"] = ("adu/s", "master dark is scaled per second")
        mdark_file = dir_datacalib / f"mdark_B{binning}.fits"
        mdark = mdark.astype(np.float32)  # convert to float32
        fits.writeto(mdark_file, mdark, header, overwrite=True)
        tmcalib = update_mcalibs(tmcalib, mdark_file, header, obsparam)
        new_dark = True
        logger.info(
            f"Created master DARK (B{binning}) from {len(darks)} frames -> {mdark_file}"
        )
    elif len(tmcalib[tmcalib["type"] == "DARK"]) > 0:
        mdark_file = get_mcalib(
            tmcalib,
            "DARK",
            binning,
            date_obs,
            readoutm=readoutm,
            naxis=naxis,
            max_age_days=max_age_days,
        )
        if mdark_file is not None:
            mdark = fits.getdata(mdark_file)

    # flat
    tflats = traw[traw["type"] == "FLAT"]
    mflats_list, filter_list = [], []
    for filter in set(tflats["filter"]):
        flats = tflats[tflats["filter"] == filter]["filename"]
        if len(flats) < nmin:
            continue
        if mbias is None or mdark is None:
            missing = "bias" if mbias is None else "dark"
            logger.warning(
                f"Cannot build master flat {filter} B{binning}: missing master {missing}"
            )
            continue
        mflat = calibration.master_flat(
            files=flats, bias=mbias, dark=mdark, fun_load=_fun_load, fun_exp=_fun_exp
        )
        mflats_list.append(mflat)
        filter_list.append(filter)
        header = fits.getheader(flats[0])
        header = edit_header(
            header, n=len(flats), mbias_file=mbias_file, mdark_file=mdark_file
        )
        mflat_file = f"mflat_{header[obsparam['filter']]}_B{binning}.fits"
        mflat_file = dir_datacalib / mflat_file
        mflat = mflat.astype(np.float32)  # convert to float32
        fits.writeto(mflat_file, mflat, header, overwrite=True)
        tmcalib = update_mcalibs(tmcalib, mflat_file, header, obsparam)
        logger.info(
            f"Created master FLAT (B{binning}, {filter}) from {len(flats)} "
            f"frames -> {mflat_file}"
        )

    # update master calibs log table (ECSV: dtypes round-trip exactly); paths
    # are stored relative to the datacalib root so the tree stays portable
    twrite = tmcalib.copy()
    twrite["filename"] = _relativize_paths(
        twrite["filename"], Path(logfile_mcalibs).parent
    )
    twrite.write(logfile_mcalibs, format="ascii.ecsv", overwrite=True)

    # Plot master calibs
    if display:
        ncols = 2 + len(mflats_list)
        fig, axes = plt.subplots(
            sharex=True, sharey=True, nrows=1, ncols=ncols, figsize=(18, 5)
        )
        if new_bias:
            axes[0].imshow(viz.z_scale(mbias), cmap="Greys_r", origin="lower")
        axes[0].set_title("bias")
        if new_dark:
            axes[1].imshow(viz.z_scale(mdark), cmap="Greys_r", origin="lower")
        axes[1].set_title("dark")
        for i, mflat in enumerate(mflats_list):
            axes[2 + i].imshow(viz.z_scale(mflat), cmap="Greys_r", origin="lower")
            axes[2 + i].set_title(f"flat {filter_list[i]}")
        fig.suptitle(f"{obsparam['observatory_name']} - {date_obs} - B{binning}")
        plt.tight_layout()
        plt.show()

    return tmcalib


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


def main(
    dir_dataraw,
    display=False,
    plate_solve=False,
    safe_mode=False,
    nstars=15,
    threshold=20,
    interactive=False,
    telescopes_path=None,
    nmin=5,
    max_master_age=MAX_MASTER_AGE_DAYS,
    video=True,
    fps=5,
    solver="twirl",
    astrometry_cache=None,
):
    """Process one night: log, trim, build masters, calibrate, video.

    Parameters
    ----------
    dir_dataraw : pathlib.Path, required
        Night directory, expected at ``<observatory>/dataraw/<night>``.
    nmin : int, optional
        Minimum number of frames required to build a master frame.
    max_master_age : float, optional
        Warn when a reused master is older than this (days).
    video : bool, optional
        Make the MP4 of the calibrated science frames.
    fps : int, optional
        Frames per second of the video.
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
    logger = setup_logger(dir_datacalib)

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


#
# --- ARGS PARSER -------------------------------------------------------------
#
def cli():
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
        "$PHOT_CALIB_TELESCOPES and ~/.config/phot_calib/telescopes.toml)",
        type=str,
        default=None,
    )

    args = parser.parse_args()

    listraw = Path(args.listraw).resolve()
    display = args.display
    plate_solve = args.plate_solve
    safe_mode = args.safe_mode
    nstars = args.nstars
    interactive = args.interactive
    telescopes_path = args.telescopes

    #
    # --- SCRIPT CODE ---------------------------------------------------------
    #

    dir_dataraw_list = []
    with open(listraw, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            dir_dataraw_list.append(listraw.parent / line)

    failed = run_nights(
        dir_dataraw_list,
        display=display,
        plate_solve=plate_solve,
        safe_mode=safe_mode,
        nstars=nstars,
        threshold=args.threshold,
        interactive=interactive,
        telescopes_path=telescopes_path,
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
