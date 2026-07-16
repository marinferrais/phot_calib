"""Master calibration frames: build, log, and reuse policy (DESIGN.md §4.3).

Masters are built per binning (and readout mode / filter) when enough frames
exist; otherwise the nearest-in-time master from the cumulative master log is
reused — shape- and mode-aware, skipping entries missing on disk, warning when
the reused master is stale. The log is ECSV with paths stored relative to the
``datacalib`` root so the data tree stays portable.
"""

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import ascii, fits
from astropy.table import Table, unique, vstack
from astropy.time import Time
from eloy import calibration, viz

from phot_calib.registry import normalize_imagetyp

logger = logging.getLogger(__name__)

# Warn when the nearest reusable master calibration frame is older than this
# many days relative to the science frames being calibrated.
MAX_MASTER_AGE_DAYS = 14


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
    # vstack (not add_row) so string columns widen to the data: appending a
    # value longer than the column's current fixed width (e.g. a deep absolute
    # master path into a legacy U200 column) must never silently truncate
    row = Table(rows=[new_row], names=t.colnames)
    t = vstack([t, row], metadata_conflicts="silent")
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
            f"Nearest master {typ} ({label}) is {age:.0f} days from the science frames: {selected}"
        )
    else:
        logger.info(f"Using master {typ} ({label}): {selected} ({age:.1f} d from science frames)")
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
        logger.info(f"Created master BIAS (B{binning}) from {len(bias)} frames -> {mbias_file}")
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
    if len(darks) >= nmin and mbias_file is None:
        # never silently drop data: tonight's darks are unusable without a
        # bias to subtract, so say why before falling back to the reuse path
        logger.warning(
            f"{len(darks)} DARK frames available (>= nmin={nmin}) but no "
            f"master bias to subtract: skipping tonight's darks and falling "
            f"back to the master log"
        )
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
        logger.info(f"Created master DARK (B{binning}) from {len(darks)} frames -> {mdark_file}")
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
        header = edit_header(header, n=len(flats), mbias_file=mbias_file, mdark_file=mdark_file)
        mflat_file = f"mflat_{header[obsparam['filter']]}_B{binning}.fits"
        mflat_file = dir_datacalib / mflat_file
        mflat = mflat.astype(np.float32)  # convert to float32
        fits.writeto(mflat_file, mflat, header, overwrite=True)
        tmcalib = update_mcalibs(tmcalib, mflat_file, header, obsparam)
        logger.info(
            f"Created master FLAT (B{binning}, {filter}) from {len(flats)} frames -> {mflat_file}"
        )

    # update master calibs log table (ECSV: dtypes round-trip exactly); paths
    # are stored relative to the datacalib root so the tree stays portable
    twrite = tmcalib.copy()
    twrite["filename"] = _relativize_paths(twrite["filename"], Path(logfile_mcalibs).parent)
    twrite.write(logfile_mcalibs, format="ascii.ecsv", overwrite=True)

    # Plot master calibs
    if display:
        ncols = 2 + len(mflats_list)
        fig, axes = plt.subplots(sharex=True, sharey=True, nrows=1, ncols=ncols, figsize=(18, 5))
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


def run_masters(ctx, rec):
    """Stage 3 — build (or reuse) the night's master calibrations per binning."""
    twork = ctx.twork
    if len(twork[twork["type"] != "LIGHT"]) == 0:
        logger.info("No calibration frame to process")
        return
    for binning in set(twork["bin"]):
        twork_b = twork[twork["bin"] == binning]
        logger.info(f"Building B{binning} master calibrations...")
        make_mcalibs(
            twork_b,
            ctx.obsparam,
            ctx.logfile_mcalibs,
            ctx.dir_datacalib,
            nmin=ctx.options.nmin,
            display=ctx.options.display,
            max_age_days=ctx.options.max_master_age,
        )
    logger.info(f"Master calibrations built and logged to {ctx.logfile_mcalibs}")
