#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.12"
# dependencies = [
#     "eloy>=0.0.11b0",
#     "twirl",
#     "astropy",
#     "matplotlib",
#     "numpy",
#     "tqdm",
# ]
# ///

"""FITS_PLATESOLVE - Plate solve FITS images

creation : MAR 2026
"""

#
# --- IMPORTS -----------------------------------------------------------------
#

import argparse
import logging
from tqdm.auto import tqdm

# FITS manipulation
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u

# Plotting
import matplotlib.pyplot as plt

import numpy as np

# eloy
from eloy import detection, viz
from twirl import compute_wcs, gaia_radecs
from twirl.geometry import sparsify

import contextlib
import os

# pipeline-specific imports
try:
    from phot_calib.telescopes import get_telescope_parameters
except ImportError:  # standalone script: telescopes.py sits next to this file
    from telescopes import get_telescope_parameters  # type: ignore

# module logger; captured by the "phot_calib" package logger when run from the
# pipeline, and falls back to the root last-resort handler when run standalone.
logger = logging.getLogger(__name__)

#
# --- FUNCTIONS ---------------------------------------------------------------
#


@contextlib.contextmanager
def suppress_output():
    with (
        contextlib.redirect_stdout(open(os.devnull, "w")),
        contextlib.redirect_stderr(open(os.devnull, "w")),
    ):
        yield


def check_wcs_quality(wcs, sources_xy, gaia_coords, match_radius=3.0, verbose=True):
    """
    Check WCS quality by cross-matching detected sources with GAIA catalog.

    Parameters
    ----------
    header      : FITS header containing WCS solution
    sources_xy  : array of shape (N, 2) — pixel coordinates (x, y) of detected sources
    gaia_coords : SkyCoord — GAIA catalog coordinates
    match_radius: float — matching radius in arcseconds
    verbose     : bool — print summary

    Returns
    -------
    rms_ra      : RMS in RA direction (arcsec)
    rms_dec     : RMS in Dec direction (arcsec)
    rms_total   : total RMS (arcsec)
    n_matches   : number of matched sources
    """

    # Convert detected source pixel coords to sky coords
    sources_ra, sources_dec = wcs.all_pix2world(sources_xy[:, 0], sources_xy[:, 1], 0)
    sources_coords = SkyCoord(ra=sources_ra * u.deg, dec=sources_dec * u.deg)
    gaia_coords = SkyCoord(ra=gaia_coords[:, 0] * u.deg, dec=gaia_coords[:, 1] * u.deg)

    # Cross-match sources with GAIA
    idx, sep, _ = sources_coords.match_to_catalog_sky(gaia_coords)

    # Keep only matches within match_radius
    match_mask = sep < match_radius * u.arcsec
    n_matches = match_mask.sum()

    if n_matches == 0:
        logger.warning("No matches found — WCS may be completely wrong")
        return None, None, None, 0

    # Matched pairs
    matched_sources = sources_coords[match_mask]
    matched_gaia = gaia_coords[idx[match_mask]]

    # Compute residuals in RA and Dec (arcsec)
    delta_ra = (matched_sources.ra - matched_gaia.ra).to(u.arcsec).value
    delta_dec = (matched_sources.dec - matched_gaia.dec).to(u.arcsec).value

    # Correct RA residuals for cos(dec) projection
    cos_dec = np.cos(matched_gaia.dec.to(u.rad).value)
    delta_ra = delta_ra * cos_dec

    # Compute RMS
    rms_ra = np.sqrt(np.mean(delta_ra**2))
    rms_dec = np.sqrt(np.mean(delta_dec**2))
    rms_total = np.sqrt(np.mean(delta_ra**2 + delta_dec**2))

    if verbose:
        tqdm.write(f"Matched sources : {n_matches} / {len(sources_xy)}")
        # tqdm.write(f"RMS RA          : {rms_ra:.3f} arcsec")
        # tqdm.write(f"RMS Dec         : {rms_dec:.3f} arcsec")
        tqdm.write(f"RMS total       : {rms_total:.3f} arcsec")
        tqdm.write(
            f"Max residual    : {np.sqrt(delta_ra**2 + delta_dec**2).max():.3f} arcsec"
        )

    return rms_ra, rms_dec, rms_total, n_matches


def display_wcs(wcs, data, all_radecs, file):
    radecs_xy = np.array(wcs.world_to_pixel_values(all_radecs))[0:300]
    fig, ax = plt.subplots(figsize=(12, 12), subplot_kw={"projection": wcs})
    ax.imshow(viz.z_scale(data), cmap="Greys_r", origin="lower")
    # Plot catalog stars
    viz.plot_marks(*radecs_xy.T, color="y")
    # Add coordinate grid
    ax.coords.grid(True, color="white", alpha=0.2, linestyle="--")
    fig.suptitle(file)
    ax.set_xlabel("RA")
    ax.set_ylabel("Dec")
    # Format tick labels
    ra = ax.coords["ra"]
    dec = ax.coords["dec"]
    ra.set_format_unit("hourangle")
    dec.set_format_unit("deg")
    ra.set_major_formatter("hh:mm:ss")
    dec.set_major_formatter("dd:mm:ss")
    # Tick spacing
    ra.set_ticks(spacing=1 * u.arcmin)
    dec.set_ticks(spacing=1 * u.arcmin)
    fig.tight_layout()
    plt.show()


def fits_platesolve(
    filenames,
    nstars=15,
    safe_mode=False,
    verbose=False,
    display=False,
    interactive=False,
    telescopes_path=None,
):
    """

    Parameters
    ----------

    Returns
    -------

    """
    if len(filenames) == 0:
        print("No files to plate-solve")
        return
    elif verbose:
        print(f"Starting plate-solving for {len(filenames)} images ...")
    telescope_parameters = get_telescope_parameters(telescopes_path)
    file = filenames[len(filenames) // 2]
    with fits.open(file) as hdul:
        data = hdul[0].data
        header = hdul[0].header
        # get telescope specific params dict
        obsparam = telescope_parameters[f"{header['TELESCOP']} {header['INSTRUME']}"]
        # get pixel scale in degree
        pixel_scale = header[obsparam["binning"][0]] * obsparam["px_scale"] / 3600
        # size of the field-of-view
        fov = data.shape[1] * pixel_scale
        # RA/Dec coordinates of the image
        ra = header[obsparam["ra"]]
        dec = header[obsparam["dec"]]
        if obsparam["radec_separator"] == "XXX":
            center = SkyCoord(ra, dec, unit=("deg", "deg"))
        else:
            center = SkyCoord(ra, dec, unit=("h", "deg"))
        if verbose:
            print(f"Field center : {center.to_string('hmsdms')}")
            print("Querying GAIA catalog ...")
        with suppress_output():
            all_radecs = gaia_radecs(center, 1.5 * fov)
        # we only keep stars 0.01 degree apart from each other
        all_radecs = sparsify(all_radecs, 0.01)

    for file in tqdm(filenames, desc="Plate-solving ..."):
        if verbose:
            tqdm.write(f"Plate-solving {file} ...")
        with fits.open(file, mode="update") as hdul:
            # read image data and header
            data = hdul[0].data
            header = hdul[0].header

            if safe_mode:
                # get telescope specific params dict
                obsparam = telescope_parameters[
                    f"{header['TELESCOP']} {header['INSTRUME']}"
                ]
                # get pixel scale in degree
                pixel_scale = (
                    header[obsparam["binning"][0]] * obsparam["px_scale"] / 3600
                )
                # size of the field-of-view
                fov = data.shape[1] * pixel_scale
                # RA/Dec coordinates of the image
                ra = header[obsparam["ra"]]
                dec = header[obsparam["dec"]]
                if obsparam["radec_separator"] == "XXX":
                    center = SkyCoord(ra, dec, unit=("deg", "deg"))
                else:
                    center = SkyCoord(ra, dec, unit=("h", "deg"))
                if verbose:
                    tqdm.write(f"Image center : {center.to_string('hmsdms')}")
                all_radecs = gaia_radecs(center, 1.5 * fov)
                # we only keep stars 0.01 degree apart from each other
                all_radecs = sparsify(all_radecs, 0.01)

            # detect stars coordinates
            regions = detection.stars_detection(data, threshold=20, opening=2)
            regions = sorted(
                regions, key=lambda x: x.image_intensity.sum(), reverse=True
            )
            coords = np.array([r.centroid_weighted[::-1] for r in regions])[0:nstars]

            # compute WCS
            try:
                with suppress_output():
                    wcs = compute_wcs(coords, all_radecs[0:nstars], tolerance=10)
            except Exception as e:
                logger.error(f"Error occurred while plate-solving {file}: {e}")
                continue
            if wcs is None:
                logger.warning(f"Plate-solving failed for {file}")
                continue

            # Check WCS
            _, _, rms_total, n_matches = check_wcs_quality(
                wcs, coords, all_radecs[0:nstars], match_radius=3.0, verbose=verbose
            )
            match_fraction = n_matches / len(coords)
            bad_wcs_reason = None
            if match_fraction < 0.3:
                bad_wcs_reason = (
                    f"only {n_matches}/{len(coords)} sources matched (< 30%)"
                )
            elif rms_total > 2.0:
                bad_wcs_reason = f"high RMS ({rms_total:.2f} arcsec)"

            if bad_wcs_reason is not None:
                logger.warning(f"Unreliable WCS for {file}: {bad_wcs_reason}")
                if interactive:
                    # opt-in: let a human inspect and decide
                    display_wcs(wcs, data, all_radecs, file)
                    answer = (
                        input("Skip this image and continue? [Y/n] ").strip().lower()
                    )
                    if answer in ("n", "no", "false"):
                        raise RuntimeError(f"Plate-solving aborted by user at {file}")
                # unattended (or user chose to skip): drop the frame, leave WCS unwritten
                logger.warning(f"Skipping {file} — WCS not written")
                continue

            # save as FITS
            hdul[0].header.update(wcs.to_header())
            hdul.flush()  # write changes to disk

            if display:
                display_wcs(wcs, data, all_radecs, file)

            if verbose:
                tqdm.write("Plate-solving done")


#
# --- ARGS PARSER -------------------------------------------------------------
#
if __name__ == "__main__":
    # command line arguments
    parser = argparse.ArgumentParser(
        description="Plate-solve fits images",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument("filenames", help="list of fits files", nargs="+")
    parser.add_argument(
        "-n", "--nstars", help="Number of catalog stars to use", type=int, default=15
    )
    parser.add_argument(
        "-sm",
        "--safe_mode",
        help="Recompute the pixel scale, image center and get update gaia catalog for each images (safer but slower)",
        action="store_true",
    )
    parser.add_argument("-v", "--verbose", help="Verbose mode", action="store_true")
    parser.add_argument(
        "-d", "--display", help="Display plate-solved image", action="store_true"
    )
    parser.add_argument(
        "-i",
        "--interactive",
        help="Prompt to inspect/skip frames with an unreliable WCS "
        "(default: skip them automatically)",
        action="store_true",
    )
    parser.add_argument(
        "-t",
        "--telescopes",
        help="Path to a user telescope TOML config",
        type=str,
        default=None,
    )

    args = parser.parse_args()

    filenames = sorted(args.filenames)
    nstars = args.nstars
    safe_mode = args.safe_mode
    verbose = args.verbose
    display = args.display
    interactive = args.interactive
    telescopes_path = args.telescopes

    #
    # --- SCRIPT CODE ---------------------------------------------------------
    #
    if ("*" in filenames[0]) or ("?" in filenames[0]):
        from glob import glob

        # filenames = sorted(Path().glob(filenames[0]))
        filenames = sorted(glob(filenames[0]))
    if len(filenames) == 0:
        print("No file found with the given pattern")
        exit(1)
    fits_platesolve(
        filenames,
        nstars=nstars,
        safe_mode=safe_mode,
        verbose=verbose,
        display=display,
        interactive=interactive,
        telescopes_path=telescopes_path,
    )
