#!/usr/bin/env -S uv run --script

"""FITS_PLATESOLVE - Plate solve FITS images

Orchestration only: detection, refinement/quality gating and the blind-solve
backends live in the pure :mod:`phot_calib.solve` library; this module chains
them per frame (cheapest-prior-first), writes the accepted WCS + provenance
into the headers, and provides the CLI.

creation : MAR 2026
"""

#
# --- IMPORTS -----------------------------------------------------------------
#

import argparse
import logging
import sys
from datetime import datetime

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from eloy import viz
from tqdm.auto import tqdm

# solving logic lives in the pure phot_calib.solve library; the historical
# module-level names are kept as aliases so existing callers/tests still work.
from phot_calib.solve.backends import (  # noqa: F401
    _ASTROMETRY_SCALE_UPPER_ARCMIN,
    ASTROMETRY_NSTARS,
    ASTROMETRY_SERIES,
    DEFAULT_ASTROMETRY_CACHE,
    FOOTPRINT_MARGIN,
    FOV_QUERY_MARGIN,
    SPARSIFY_SEP_PX,
    build_astrometry_solver,
    suppress_output,
)
from phot_calib.solve.backends import (
    astrometry_scales as _astrometry_scales,  # noqa: F401
)
from phot_calib.solve.backends import (
    astrometry_solve as _astrometry_solve,  # noqa: F401
)
from phot_calib.solve.backends import blind_solve as _blind_solve  # noqa: F401
from phot_calib.solve.backends import field_geometry as _field_geometry  # noqa: F401
from phot_calib.solve.backends import field_setup as _field_setup  # noqa: F401
from phot_calib.solve.detect import detect_sources as _detect_sources  # noqa: F401
from phot_calib.solve.refine import (  # noqa: F401
    REFINE_MIN_STARS,
    REFINE_TOL_PX,
    check_wcs_quality,
)
from phot_calib.solve.refine import header_wcs_prior as _header_wcs_prior  # noqa: F401
from phot_calib.solve.refine import refine_wcs as _refine_wcs  # noqa: F401
from phot_calib.solve.refine import (
    strip_wcs_keywords as _strip_wcs_keywords,  # noqa: F401
)
from phot_calib.solve.refine import (
    wcs_quality_reason as _wcs_quality_reason,  # noqa: F401
)

# pipeline-specific imports
from phot_calib.telescopes import resolve_obsparam

# module logger; captured by the "phot_calib" package logger when run from the
# pipeline, and falls back to the root last-resort handler when run standalone.
# Use the package-qualified name when run as a script so records still reach
# the pipeline's handlers.
logger = logging.getLogger(
    "phot_calib.fits_platesolve" if __name__ == "__main__" else __name__
)

#
# --- FUNCTIONS ---------------------------------------------------------------
#


def display_wcs(wcs, data, all_radecs, coords, file):
    """Show the image with the detected sources + catalog stars and a coordinate grid overlaid,
    to visually inspect a WCS solution."""
    radecs_xy = np.array(wcs.world_to_pixel_values(all_radecs))[0:300]
    fig, ax = plt.subplots(figsize=(12, 12), subplot_kw={"projection": wcs})
    ax.imshow(viz.z_scale(data), cmap="Greys_r", origin="lower")
    # Plot catalog stars
    viz.plot_marks(*radecs_xy.T, color="y", ms=8)
    viz.plot_marks(*coords.T, color="cyan", ms=10, alpha=0.7)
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
    ncatalog=30,
    safe_mode=False,
    threshold=20,
    solver="twirl",
    astrometry_cache=None,
    verbose=False,
    display=False,
    interactive=False,
    telescopes_path=None,
):
    """Plate-solve FITS images in place (WCS written into the headers).

    Each frame is solved from the cheapest usable prior, in order:

    1. the *propagated* reference (because a series shares one pointing, the
       previous frame's accepted solution is refined with a cheap cross-match
       + refit),
    2. the frame's own approximate header WCS, when the acquisition software
       wrote one (refine as above — this also rescues crowded fields where
       the blind quad search fails),
    3. a fresh blind solve (first frame without a header WCS, large drift,
       meridian flip).

    This is much faster and more robust than blind-solving every frame. Frames
    whose solution is unreliable are skipped (or prompted for with
    ``interactive``) and left without WCS.

    The blind solve uses one of two backends (``solver``):
      - ``"twirl"`` (default, no extra dependency): quad matching against Gaia.
        Best on sparse fields; struggles on dense / saturated ones.
      - ``"astrometry"``: astrometry.net via the optional ``astrometry`` package
        (Linux/macOS). Far more robust on dense / saturated fields, constrained
        by the known pixel scale and header pointing.

    Either way the Gaia catalog is queried from the middle file (its diagonal
    FOV, filtered to the footprint) for the propagation refine and the quality
    check; ``safe_mode`` re-queries per frame and disables propagation.

    Parameters
    ----------
    filenames : list, required
        FITS files to solve.
    nstars : int, optional
        Number of detected sources used for matching (twirl backend).
    ncatalog : int, optional
        Number of brightest catalog stars used for the twirl blind solve.
    threshold : float, optional
        Initial star-detection threshold (lowered adaptively if too few sources).
    solver : {"twirl", "astrometry"}, optional
        Blind-solve backend.
    astrometry_cache : str or pathlib.Path, optional
        Directory for astrometry.net index files (default: DEFAULT_ASTROMETRY_CACHE).

    Returns
    -------
    list of dict
        One QC record per attempted frame — ``file, solved, method, solver,
        rms_arcsec, n_matches, n_detected, reason`` — for the night's
        ``platesolve.ecsv`` table (DESIGN.md §4.5).
    """
    if len(filenames) == 0:
        print("No files to plate-solve")
        return []
    elif verbose:
        print(f"Starting plate-solving for {len(filenames)} images ...")

    # interactive prompting needs a real terminal; in an unattended run (batch
    # night, CI, redirected stdin) fall back to auto-skipping bad frames rather
    # than blocking forever on input()
    if interactive and not sys.stdin.isatty():
        logger.warning(
            "--interactive requested but stdin is not a TTY; falling back to "
            "non-interactive (frames with an unreliable WCS are skipped)"
        )
        interactive = False

    # more detected sources help astrometry.net; twirl stays at nstars
    n_detect = ASTROMETRY_NSTARS if solver == "astrometry" else nstars

    # field setup from the middle file of the list (safe_mode redoes it per
    # file instead)
    file = filenames[len(filenames) // 2]
    with fits.open(file) as hdul:
        data = hdul[0].data
        header = hdul[0].header
    obsparam = resolve_obsparam(header, telescopes_path=telescopes_path)
    all_radecs = _field_setup(data, header, obsparam, verbose=verbose)
    center, pixel_scale, diagonal = _field_geometry(data, header, obsparam)

    # build the astrometry.net solver once, sized to this field
    astro_solver = None
    if solver == "astrometry":
        astro_solver = build_astrometry_solver(diagonal * 60, astrometry_cache)

    def blind(coords, center, pixel_scale, diagonal, file):
        """Dispatch a blind solve on the selected backend."""
        if solver == "astrometry":
            return _astrometry_solve(
                astro_solver,
                coords,
                center.ra.deg,
                center.dec.deg,
                pixel_scale * 3600,
                max(1.0, diagonal),
                file,
            )
        return _blind_solve(coords, all_radecs, ncatalog, file)

    reference_wcs = None  # freshest accepted solution, propagated to the next frame
    n_blind = n_refined = n_skipped = 0
    qc_rows = []

    def qc(file, n_detected, solved=False, method="", rms=None, n_matches=0, reason=""):
        qc_rows.append(
            {
                "file": str(file),
                "solved": bool(solved),
                "method": method,
                "solver": solver,
                "rms_arcsec": float(rms) if rms is not None else float("nan"),
                "n_matches": int(n_matches),
                "n_detected": int(n_detected),
                "reason": reason,
            }
        )

    for file in tqdm(filenames, desc="Plate-solving ..."):
        if verbose:
            tqdm.write(f"Plate-solving {file} ...")
        with fits.open(file, mode="update") as hdul:
            # read image data and header
            data = hdul[0].data
            header = hdul[0].header

            if safe_mode:
                # redo the field setup with this frame's own pointing; a per-frame
                # pointing means the previous solution is not a valid prior
                obsparam = resolve_obsparam(header, telescopes_path=telescopes_path)
                all_radecs = _field_setup(data, header, obsparam, verbose=verbose)
                center, pixel_scale, diagonal = _field_geometry(data, header, obsparam)
                reference_wcs = None

            coords = _detect_sources(
                data, obsparam, n_detect, threshold, verbose=verbose
            )
            if len(coords) < 4:
                logger.warning(
                    f"Too few sources detected in {file} ({len(coords)}): skipping"
                )
                qc(file, len(coords), reason=f"only {len(coords)} sources detected")
                n_skipped += 1
                continue

            # cheap path: refine from the propagated prior
            wcs = None
            refined = False
            if reference_wcs is not None:
                wcs = _refine_wcs(reference_wcs, coords, all_radecs)
                refined = wcs is not None

            # next: the frame's own approximate header WCS as prior (telescope
            # solutions are typically good to a few pixels). This solves
            # crowded fields where the blind quad search fails; a *wrong*
            # header WCS simply finds no matches and falls through to blind.
            if wcs is None:
                header_wcs = _header_wcs_prior(header)
                if header_wcs is not None:
                    wcs = _refine_wcs(header_wcs, coords, all_radecs)
                    if wcs is not None:
                        # second pass from the fitted solution tightens the fit
                        wcs = _refine_wcs(wcs, coords, all_radecs) or wcs
                    refined = wcs is not None

            # blind fallback (first frame, or refine did not find enough matches)
            if wcs is None:
                wcs = blind(coords, center, pixel_scale, diagonal, file)
                if wcs is None:
                    logger.warning(f"Plate-solving failed for {file}")
                    qc(file, len(coords), reason="blind solve failed")
                    n_skipped += 1
                    continue

            rms_total, n_matches, reason = _wcs_quality_reason(
                wcs, coords, all_radecs, verbose=verbose
            )
            # a refine can produce a bad WCS after a real field shift; retry blind
            # before giving up on the frame
            if reason is not None and refined:
                wcs_blind = blind(coords, center, pixel_scale, diagonal, file)
                if wcs_blind is not None:
                    rms_b, nm_b, reason_b = _wcs_quality_reason(
                        wcs_blind, coords, all_radecs, verbose=verbose
                    )
                    if reason_b is None:
                        wcs, rms_total, n_matches, reason, refined = (
                            wcs_blind,
                            rms_b,
                            nm_b,
                            None,
                            False,
                        )

            if display:
                display_wcs(wcs, data, all_radecs, coords, file)

            if reason is not None:
                logger.warning(f"Unreliable WCS for {file}: {reason}")
                if interactive:
                    # opt-in: let the user inspect and decide
                    display_wcs(wcs, data, all_radecs, coords, file)
                    answer = (
                        input("Skip this image and continue? [Y/n] ").strip().lower()
                    )
                    if answer in ("n", "no", "false"):
                        raise RuntimeError(f"Plate-solving aborted by user at {file}")
                # unattended (or user chose to skip): drop the frame, leave WCS unwritten
                logger.warning(f"Skipping {file} — WCS not written")
                qc(
                    file,
                    len(coords),
                    method="refined" if refined else "blind",
                    rms=rms_total,
                    n_matches=n_matches,
                    reason=reason,
                )
                n_skipped += 1
                continue

            # accept: replace any prior WCS representation with the new one,
            # then stamp solve provenance, and propagate it to the next frame
            _strip_wcs_keywords(hdul[0].header)
            hdul[0].header.update(wcs.to_header())
            hdul[0].header["PLTSOLVD"] = (True, "Plate-solved by phot_calib")
            hdul[0].header["WCSSOLVR"] = (solver, "Blind-solve backend")
            hdul[0].header["WCSMETH"] = (
                "refined" if refined else "blind",
                "How this WCS was obtained",
            )
            if rms_total is not None:
                hdul[0].header["WCSRMS"] = (
                    round(float(rms_total), 3),
                    "WCS RMS residual [arcsec]",
                )
            hdul[0].header["WCSNMTCH"] = (int(n_matches), "WCS matched stars")
            hdul[0].header["WCSDATE"] = (
                datetime.now().isoformat(timespec="seconds"),
                "Plate-solving date",
            )
            hdul.flush()  # write changes to disk
            reference_wcs = wcs
            qc(
                file,
                len(coords),
                solved=True,
                method="refined" if refined else "blind",
                rms=rms_total,
                n_matches=n_matches,
            )
            if refined:
                n_refined += 1
            else:
                n_blind += 1

            if verbose:
                tqdm.write(f'Plate-solving done (rms {rms_total:.2f}", {n_matches})')

    logger.info(
        f"Plate-solving: {n_blind} blind-solved, {n_refined} refined from prior, "
        f"{n_skipped} skipped"
    )
    return qc_rows


#
# --- ARGS PARSER -------------------------------------------------------------
#
def cli(argv=None):
    # command line arguments
    parser = argparse.ArgumentParser(
        description="Plate-solve fits images",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument("filenames", help="list of fits files", nargs="+")
    parser.add_argument(
        "-n",
        "--nstars",
        help="Number of detected sources used for matching",
        type=int,
        default=15,
    )
    parser.add_argument(
        "--ncatalog",
        help="Number of brightest catalog stars used for the blind solve",
        type=int,
        default=30,
    )
    parser.add_argument(
        "--threshold",
        help="Initial star-detection threshold (lowered adaptively)",
        type=int,
        default=20,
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
        "--solver",
        help="Blind-solve backend: 'twirl' (default, no extra deps) or "
        "'astrometry' (astrometry.net, more robust on dense fields; needs the "
        "'astrometry' extra, Linux/macOS)",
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
        "-t",
        "--telescopes",
        help="Path to a user telescope TOML config",
        type=str,
        default=None,
    )

    args = parser.parse_args(argv)

    filenames = sorted(args.filenames)

    if ("*" in filenames[0]) or ("?" in filenames[0]):
        from glob import glob

        filenames = sorted(glob(filenames[0]))
    if len(filenames) == 0:
        print("No file found with the given pattern")
        raise SystemExit(1)
    fits_platesolve(
        filenames,
        nstars=args.nstars,
        ncatalog=args.ncatalog,
        threshold=args.threshold,
        solver=args.solver,
        astrometry_cache=args.astrometry_cache,
        safe_mode=args.safe_mode,
        verbose=args.verbose,
        display=args.display,
        interactive=args.interactive,
        telescopes_path=args.telescopes,
    )


if __name__ == "__main__":
    cli()
