#!/usr/bin/env -S uv run --script

"""FITS_TRIM - Trim fits images

creation : FEB 2026
"""

#
# --- IMPORTS -----------------------------------------------------------------
#

# Command line arguments parser
import argparse
import logging

# Filesytem paths
from pathlib import Path

# FITS manipulation
from astropy.io import fits

# Plotting
import matplotlib.pyplot as plt

import numpy as np

# Image vizualization
from eloy.viz import z_scale

# module logger; captured by the "phot_calib" package logger from the pipeline.
# Use the package-qualified name when run as a script so records still reach
# the pipeline's handlers.
logger = logging.getLogger(
    "phot_calib.fits_trim" if __name__ == "__main__" else __name__
)

#
# --- FUNCTIONS ---------------------------------------------------------------
#


def fits_trim(file, trim, overwrite=False, verbose=False, display=False, outdir=None):
    """Trim fits images

    Parameters
    ----------
    file : {str, pathlib.PosixPath}, required
        Path to the fits file.
    trim : list, required
        List with for element containing the slicing indexes
    outdir : {str, pathlib.Path}, optional
        If given, write the trimmed image to ``outdir`` (keeping the same
        basename) and leave the input file untouched. Takes precedence over
        ``overwrite``.

    Returns
    -------
    pathlib.Path
        Path to the (trimmed) output file.
    """
    if len(trim) == 1:
        trim = [trim[0], -trim[0], trim[0], -trim[0]]
    elif len(trim) == 4:
        trim = [trim[0], -trim[1], trim[2], -trim[3]]
    else:
        raise ValueError(f"Trim must have 1 or 4 values : {trim}")
    file = Path(file)
    # memmap=False so the input file is not left locked (Windows) when the
    # output overwrites it in place.
    data = fits.getdata(file, memmap=False)
    header = fits.getheader(file)
    if "TRIM" in header.keys():
        if verbose:
            print(f"File already trimmed to {trim} : {file}")
        return file
    header["TRIM"] = f"Trim is {trim}"
    if trim[1] == 0:
        trim[1] = data.shape[1] + 1
    if trim[3] == 0:
        trim[3] = data.shape[0] + 1
    datat = data[trim[2] : trim[3], trim[0] : trim[1]]
    if verbose:
        print(f"> Trimming : {file}")
        print(f"> Trim : {trim}")
        print(f"> Shape before : {data.shape}")
        print(f"> Shape after  : {datat.shape}")
    if display:
        fig, axes = plt.subplots(ncols=2, figsize=(12, 6))
        axes[0].imshow(z_scale(data), cmap="Greys_r")  # , origin="lower")
        axes[0].set_title("original")
        axes[1].imshow(z_scale(datat), cmap="Greys_r")  # , origin="lower")
        axes[1].set_title("trimmed")
        plt.tight_layout()
        plt.show()
    for i in range(2):
        if trim[(2 * i) + 1] < 0:
            trim[(2 * i) + 1] = data.shape[i - 1] + trim[(2 * i) + 1] + 1
    trim_ds = f"[{trim[0] + 1}:{trim[1] - 1},{trim[2] + 1}:{trim[3] - 1}]"
    header["TRIMDS"] = f"Trim data section is {trim_ds}"
    # shift the WCS reference pixel so a pre-existing WCS stays valid
    if "CRPIX1" in header:
        header["CRPIX1"] = header["CRPIX1"] - trim[0]
    if "CRPIX2" in header:
        header["CRPIX2"] = header["CRPIX2"] - trim[2]
    if outdir is not None:
        header["OLDNAME"] = str(file)
        outdir = Path(outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        out_file = outdir / file.name
    elif overwrite:
        out_file = file
    else:
        header["OLDNAME"] = str(file)
        out_file = file.with_stem(file.stem + "_trim")
    if verbose:
        print(f"> Writing trimmed file to : {out_file}")
    datat = datat.astype(np.float32)  # convert to float32
    fits.writeto(out_file, datat, header, overwrite=True)
    return out_file


#
# --- ARGS PARSER -------------------------------------------------------------
#
def cli(argv=None):
    # command line arguments
    parser = argparse.ArgumentParser(description="Trim fits images")

    parser.add_argument("filenames", help="list of fits files", nargs="+")
    parser.add_argument("-t", "--trim", help="Trim value. ", type=int, nargs="+")
    parser.add_argument(
        "-o",
        "--overwrite",
        help="Overwrite fits files, else add _trim to file name",
        action="store_true",
    )
    parser.add_argument("-v", "--verbose", help="Verbose mode", action="store_true")
    parser.add_argument(
        "-d", "--display", help="Display trimmed image", action="store_true"
    )

    args = parser.parse_args(argv)

    filenames = sorted(args.filenames)
    trim = args.trim
    overwrite = args.overwrite
    verbose = args.verbose
    display = args.display

    if ("*" in filenames[0]) or ("?" in filenames[0]):
        from glob import glob

        filenames = sorted(glob(filenames[0]))

    if len(filenames) == 0:
        print("No file found with the given pattern")
        raise SystemExit(1)

    for file in filenames:
        fits_trim(file, trim, overwrite=overwrite, verbose=verbose, display=display)


if __name__ == "__main__":
    cli()
