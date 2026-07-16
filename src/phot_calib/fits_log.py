"""LOG_IMAGES - Create a log of FITS images.

creation : Feb 2026
"""

#
# --- IMPORTS -----------------------------------------------------------------
#

# Command line arguments parser
import argparse
import logging
import warnings

# Filesytem paths
from pathlib import Path

# for nan handling
import numpy as np

# FITS, table and time
from astropy.io import ascii, fits
from astropy.table import Table, unique, vstack
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning

from phot_calib.naming import resolve_object

# pipeline-specific imports
from phot_calib.telescopes import (
    INSTRUMENT_TRANSLATIONS,
    normalize_imagetyp,
    resolve_obsparam,
)

# module logger; captured by the "phot_calib" package logger from the pipeline.
# Use the package-qualified name when run as a script so records still reach
# the pipeline's handlers.
logger = logging.getLogger(
    "phot_calib.fits_log" if __name__ == "__main__" else __name__
)

#
# --- FUNCTIONS ---------------------------------------------------------------
#


class NoFramesError(ValueError):
    """A directory holds no FITS frames to log.

    Subclasses ``ValueError`` for backward compatibility; callers that need to
    distinguish "nothing to log" (benign, e.g. a night whose calibration
    produced no output) from a real inconsistency (mixed telescopes/dates,
    which also raise ``ValueError``) should catch this class specifically.
    """


def get_date(date_isot):
    """
    Get date of observation from the header DATE-OBS. Return the day before if
    the observation started after midnight.
    """
    jd_obs = Time(date_isot, format="isot").jd
    jd_obs = int(jd_obs) - 0.3
    date_obs = Time(jd_obs, format="jd").isot
    return date_obs.split("T")[0]


def fits_log(dir_data: Path, verbose=False, telescopes_path=None):
    """
    Create a log of the data containing the file names, obs date, binning,
    image type, exptime, filter, ra, dec, airmass, ccd temperature, image size,
    and side of pier.

    Parameters
    ----------
    dir_data : {str, pathlib.PosixPath}, required
        Directory containing the FITS images.
    telescopes_path : {str, pathlib.Path}, optional
        Path to a user telescope TOML config (overrides env var / default).

    Returns
    -------
    t : Table
        Astropy Table with the data logs.
    """
    # get fits file names from the directory and its immediate subfolders only
    # (per-target calibrated folders, AutoFlat, ...): deeper trees belong to
    # analysis products (e.g. mophot_*/calib/) and must not enter the night
    # log. Suffixes are matched case-insensitively (glob patterns are
    # case-sensitive on Linux) and sorted for a stable order across OSes.
    dir_data = Path(dir_data)
    suffix_list = (".fits", ".fts", ".fit")
    files = sorted(
        f
        for pattern in ("*", "*/*")
        for f in dir_data.glob(pattern)
        if f.is_file() and f.suffix.lower() in suffix_list
    )

    if len(files) == 0:
        raise NoFramesError(f"No data found in {dir_data} with suffixes {suffix_list}")

    # get telescope and instrument from 1st file. Tolerant lookups, matching
    # the registry (an instrument may be resolved from INSTRUME alone when the
    # acquisition software writes no TELESCOP keyword at all).
    header = fits.getheader(files[0])
    telescope = header.get("TELESCOP", "")
    instrument = header.get("INSTRUME", "")
    instrument = INSTRUMENT_TRANSLATIONS.get(instrument, instrument)
    # get telescope specific params dict
    obsparam = resolve_obsparam(header, telescopes_path=telescopes_path)
    date = get_date(header[obsparam["date_obs"]])
    if "readoutm" in obsparam.keys():
        readoutm = header[obsparam["readoutm"]]

    # define lists to fill
    date_obs, object, bin, typ, exptime, ccd_temp = [], [], [], [], [], []
    filter, ra, dec, airmass = [], [], [], []
    naxis1, naxis2, pierside = [], [], []
    number, name = [], []
    hasWCS = []
    # memoize rocks lookups so each distinct target is resolved only once
    resolved_cache = {}

    # RA/Dec are stored either as floats (degrees) or as sexagesimal strings,
    # depending on the telescope. Use a matching missing-value sentinel so a
    # night without pointing info (e.g. flats-only) yields the same column
    # dtype as science nights and stacks cleanly into the cumulative log.
    # (np.nan on a sexagesimal telescope makes an all-float column that
    # vstack cannot merge with the string ra/dec of the yearly log.)
    radec_missing = np.nan if obsparam["radec_separator"] == "XXX" else ""

    for file in files:
        header = fits.getheader(file)

        # check for unique telescope, instrument, date obs, and readout mode.
        # an empty TELESCOP (some calib/master frames have one) is treated as a
        # wildcard, so the order in which files are scanned does not matter.
        date_i = get_date(header[obsparam["date_obs"]])
        iinstrument = header.get("INSTRUME", "")
        iinstrument = INSTRUMENT_TRANSLATIONS.get(iinstrument, iinstrument)
        itelescope = header.get("TELESCOP", "")
        if telescope and itelescope and itelescope != telescope:
            raise ValueError(
                f"Multiple telescope detected : {telescope}, {itelescope} ..."
            )
        elif iinstrument != instrument:
            raise ValueError(
                f"Multiple instrument detected : {instrument}, {iinstrument} ..."
            )
        elif date != date_i:
            raise ValueError(f"Multiple date detected : {date}, {date_i} ...")
        if "readoutm" in obsparam.keys():
            readoutm_i = header[obsparam["readoutm"]]
            if readoutm != readoutm_i:
                raise ValueError(
                    f"Multiple readout mode detected : {readoutm}, {readoutm_i} ..."
                )

        # date, binning, image type and size are structural (grouping keys):
        # fail loud if missing. The remaining metadata columns fall back to
        # a default so one incomplete header cannot abort the whole night.
        date_obs.append(header[obsparam["date_obs"]])
        bin.append(header[obsparam["binning"][0]])
        typ.append(normalize_imagetyp(header[obsparam["image_type"]]))
        naxis1.append(header[obsparam["extent"][0]])
        naxis2.append(header[obsparam["extent"][1]])
        object.append(header.get(obsparam["object"], ""))
        exptime.append(header.get(obsparam["exptime"], np.nan))
        if typ[-1] in ["LIGHT", "FLAT"]:
            filter.append(header.get(obsparam["filter"], ""))
        else:
            filter.append("")
        ra.append(header.get(obsparam["ra"], radec_missing))
        dec.append(header.get(obsparam["dec"], radec_missing))
        airmass.append(header.get(obsparam["airmass"], np.nan))
        ccd_temp.append(header.get(obsparam["ccd_temp"], np.nan))
        pierside.append(header.get("PIERSIDE", ""))

        # resolve the target's number/name for science frames only (calibration
        # frames carry a flat-field or empty OBJECT that rocks cannot identify)
        if typ[-1] == "LIGHT":
            obj = object[-1]
            if obj not in resolved_cache:
                resolved_cache[obj] = resolve_object(obj)
            num_i, name_i = resolved_cache[obj]
        else:
            num_i, name_i = "", ""
        number.append(num_i)
        name.append(name_i)

        wcs = WCS(header)
        if wcs.is_celestial:
            hasWCS.append("Yes")
        else:
            hasWCS.append("No")

    t = Table()
    t["filename"] = files
    t["date_obs"] = date_obs
    t["jd_obs"] = [Time(date, format="isot").jd for date in date_obs]
    t["object"] = object
    t["number"] = number
    t["name"] = name
    t["bin"] = bin
    t["type"] = typ
    t["exptime"] = exptime
    t["filter"] = filter
    t["ra"] = ra
    t["dec"] = dec
    t["airmass"] = airmass
    t["ccd_temp"] = ccd_temp
    t["naxis1"] = naxis1
    t["naxis2"] = naxis2
    t["pierside"] = pierside
    t["WCS"] = hasWCS
    if "readoutm" in obsparam.keys():
        t["readoutm"] = [readoutm] * len(t)
    # normalize to string columns sized to the data. A fixed U-width would
    # silently truncate long values (e.g. a comet designation past 20 chars or
    # a deep path past 200); vstack widens columns to the longest entry when
    # nights accumulate into the year log, so dynamic widths stay consistent.
    for col in ("filename", "object", "number", "name", "filter"):
        t[col] = t[col].astype(str)

    # numeric display formats only apply to numeric columns; some telescopes
    # store RA/Dec as sexagesimal strings rather than degrees
    for col, fmt in (
        ("airmass", ".3f"),
        ("ccd_temp", ".2f"),
    ):
        if np.issubdtype(t[col].dtype, np.number):
            t[col].format = fmt

    # sort chronologicaly
    t.sort("jd_obs")

    logfile = f"{obsparam['observatory_abbrv']}_{date}.log"
    logfile = dir_data / logfile
    if verbose:
        print(f"> Writing data logs to : {logfile}")
    t.write(logfile, format="ascii.rst", overwrite=True, comment=False)

    # make log of all files. Stored as ECSV so dtypes and empty values
    # round-trip exactly (RST re-read an all-blank string column as int64);
    # a legacy RST .log from older pipeline versions is migrated on first use.
    logfile_all = (
        logfile.parents[1] / f"{obsparam['observatory_abbrv']}_{date[:4]}.ecsv"
    )
    legacy_all = logfile_all.with_suffix(".log")
    tall = None
    if logfile_all.is_file():
        tall = ascii.read(logfile_all, format="ecsv")
    elif legacy_all.is_file():
        tall = ascii.read(legacy_all, format="rst")
        # repair the dtypes RST cannot preserve (all-blank string columns come
        # back as int); size to the data rather than a fixed, truncating width
        for col in (
            "filename",
            "object",
            "filter",
            "pierside",
            "readoutm",
            "number",
            "name",
        ):
            if col in tall.colnames:
                tall[col] = tall[col].astype(str)
    if tall is not None:
        tall = vstack([tall, t])
        tall = unique(tall, keys=("filename", "jd_obs"), keep="last")
        tall.sort("jd_obs")
        tall.write(logfile_all, format="ascii.ecsv", overwrite=True)
    else:
        t.write(logfile_all, format="ascii.ecsv", overwrite=True)

    return t, logfile, obsparam, date


#
# --- ARGS PARSER -------------------------------------------------------------
#
def cli(argv=None):
    # harmless per-file datfix/unitfix notices would otherwise flood the console
    # (set at the entry point, not at import, to keep library use side-effect-free)
    warnings.simplefilter("ignore", FITSFixedWarning)

    # command line arguments
    parser = argparse.ArgumentParser(
        description="Create a log of images before calibration"
    )

    parser.add_argument("dir_data", help="Directory containing the images", type=str)
    parser.add_argument("-v", "--verbose", help="Verbose mode", action="store_true")
    parser.add_argument(
        "-t",
        "--telescopes",
        help="Path to a user telescope TOML config",
        type=str,
        default=None,
    )

    args = parser.parse_args(argv)

    dir_data = Path(args.dir_data)
    verbose = args.verbose
    telescopes_path = args.telescopes

    fits_log(dir_data, verbose=verbose, telescopes_path=telescopes_path)


if __name__ == "__main__":
    cli()
