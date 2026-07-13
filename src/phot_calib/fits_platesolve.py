#!/usr/bin/env -S uv run --script

"""FITS_PLATESOLVE - Plate solve FITS images

creation : MAR 2026
"""

#
# --- IMPORTS -----------------------------------------------------------------
#

import argparse
import logging
import re
import sys
from datetime import datetime
from tqdm.auto import tqdm

# FITS manipulation
from astropy.io import fits
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.wcs.utils import fit_wcs_from_points
import astropy.units as u

# Plotting
import matplotlib.pyplot as plt

import numpy as np

# eloy
from eloy import detection, viz
from twirl import compute_wcs, gaia_radecs
from twirl.geometry import sparsify
from twirl.match import cross_match

import contextlib
import os
import warnings
from pathlib import Path

# pipeline-specific imports
from phot_calib.telescopes import resolve_obsparam

# module logger; captured by the "phot_calib" package logger when run from the
# pipeline, and falls back to the root last-resort handler when run standalone.
# Use the package-qualified name when run as a script so records still reach
# the pipeline's handlers.
logger = logging.getLogger(
    "phot_calib.fits_platesolve" if __name__ == "__main__" else __name__
)

# --- plate-solving tuning ----------------------------------------------------
# Gaia query radius as a multiple of the image half-diagonal (the frame's
# circumscribing circle); >1 leaves margin for pointing error.
FOV_QUERY_MARGIN = 1.2
# Keep queried catalog stars within this multiple of the half-diagonal of the
# header pointing (rotation-independent footprint bound).
FOOTPRINT_MARGIN = 1.1
# Minimum separation (pixels) between kept catalog stars, to drop blends.
SPARSIFY_SEP_PX = 30
# Pixel radius used to cross-match a frame against a propagated prior WCS.
REFINE_TOL_PX = 5.0
# Minimum matched stars required to trust a refine (vs. a fresh blind solve).
REFINE_MIN_STARS = 6

# --- astrometry.net backend (optional) ---------------------------------------
# The `astrometry` package (Linux/macOS only) plate-solves via astrometry.net's
# engine, which is far more robust than twirl on dense / saturated fields.
# Installed on demand via `uv sync --extra astrometry`; imported lazily so the
# core package still installs where it cannot build (e.g. Windows).
ASTROMETRY_SERIES = "series_5200"  # Gaia DR2-based index files
DEFAULT_ASTROMETRY_CACHE = Path.home() / ".cache" / "phot_calib" / "astrometry"
# Upper field width (arcmin) each astrometry.net index scale (0..19) solves.
_ASTROMETRY_SCALE_UPPER_ARCMIN = (
    2.8,
    4,
    5.6,
    8,
    11,
    16,
    22,
    30,
    42,
    60,
    85,
    120,
    170,
    240,
    340,
    480,
    680,
    1000,
    1400,
    2000,
)
# Number of detected sources handed to the astrometry solver (it handles many).
ASTROMETRY_NSTARS = 80

#
# --- FUNCTIONS ---------------------------------------------------------------
#

# WCS / distortion keywords a prior solution may have written. They are deleted
# before a fresh solution is stamped so the header carries exactly one WCS
# representation: acquisition software often writes a CD matrix, while
# ``wcs.to_header()`` writes PC + CDELT, and CD keywords left beside them make a
# header two readers can legitimately disagree on (astropy prefers PC; ds9 /
# wcstools / SExtractor prefer CD). SIP distortion terms are likewise stale.
_WCS_KEY_RE = re.compile(
    r"^(WCSAXES|CTYPE\d+|CRVAL\d+|CRPIX\d+|CUNIT\d+|CDELT\d+|CROTA\d+"
    r"|CD\d+_\d+|PC\d+_\d+|[AB]P?_\d+_\d+|[AB]P?_ORDER|[AB]P?_DMAX)$"
)


def _strip_wcs_keywords(header):
    """Delete any existing WCS / SIP distortion keywords from ``header`` in
    place, so a freshly written solution is the header's only WCS."""
    for key in list(header):
        if _WCS_KEY_RE.match(key):
            del header[key]


@contextlib.contextmanager
def suppress_output():
    """Silence the stdout/stderr chatter from eloy / twirl."""
    with open(os.devnull, "w") as devnull:
        with (
            contextlib.redirect_stdout(devnull),
            contextlib.redirect_stderr(devnull),
        ):
            yield


def _field_geometry(data, header, obsparam):
    """Return (center SkyCoord, pixel_scale [deg/px], diagonal [deg]) from the
    header pointing and telescope pixel scale. Shared by the Gaia query and the
    astrometry backend."""
    pixel_scale = header[obsparam["binning"][0]] * obsparam["px_scale"] / 3600
    height, width = data.shape[0], data.shape[1]
    diagonal = np.hypot(width, height) * pixel_scale
    ra = header[obsparam["ra"]]
    dec = header[obsparam["dec"]]
    if obsparam["radec_separator"] == "XXX":
        center = SkyCoord(ra, dec, unit=("deg", "deg"))
    else:
        center = SkyCoord(ra, dec, unit=("h", "deg"))
    return center, pixel_scale, diagonal


def _field_setup(data, header, obsparam, verbose=False):
    """Return the sparsified Gaia catalog covering the image footprint.

    The catalog is queried on the image *diagonal* (not just its width) so the
    corners of non-square frames are covered, then filtered to the footprint
    circle around the header pointing so that the brightest catalog stars are
    the ones actually on the frame.
    """
    center, pixel_scale, diagonal = _field_geometry(data, header, obsparam)
    half_diag = diagonal / 2
    if verbose:
        tqdm.write(f"Field center : {center.to_string('hmsdms')}")
        tqdm.write("Querying GAIA catalog ...")
    with suppress_output():
        # gaia_radecs' circular query uses radius = fov/2, so pass the diagonal
        # (× margin) to get a radius of FOV_QUERY_MARGIN × half-diagonal
        all_radecs = gaia_radecs(center, FOV_QUERY_MARGIN * diagonal)
    # keep only stars that can land on the frame: within the circumscribing
    # circle of the pointing (plus a margin for pointing error). Preserves the
    # brightness ordering from the query.
    catalog = SkyCoord(all_radecs[:, 0], all_radecs[:, 1], unit="deg")
    in_footprint = center.separation(catalog) < (FOOTPRINT_MARGIN * half_diag) * u.deg
    if in_footprint.any():
        all_radecs = all_radecs[in_footprint]
    else:
        logger.warning(
            "No catalog stars fall on the frame footprint; the pointing may be "
            "wrong. Keeping the full query for a blind solve."
        )
    # thin blends: minimum separation tied to the pixel scale (not a fixed angle)
    return sparsify(all_radecs, SPARSIFY_SEP_PX * pixel_scale)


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


def _detect_sources(data, obsparam, nstars, threshold, verbose=False):
    """Detect up to ``nstars`` clean point sources, ranked by peak flux.

    Rejects saturated stars and non-stellar shapes (cosmics, hot columns,
    galaxies, bad blends) whose centroids would not land where the catalog
    predicts, and lowers the detection threshold adaptively until enough
    sources are found (sparse / faint fields).
    """
    saturated = obsparam.get("saturated")
    min_sources = max(nstars, 8)
    thr = float(threshold)
    good = []
    for _ in range(5):
        regions = detection.stars_detection(data, threshold=thr, opening=2)
        good = []
        for r in regions:
            # skip saturated stars (flat-topped -> unreliable centroid)
            if saturated is not None and r.intensity_max >= saturated:
                continue
            # skip elongated / non-stellar detections
            if r.eccentricity > 0.8:
                continue
            good.append(r)
        if len(good) >= min_sources:
            break
        # too few: lower the threshold and try again (down to a floor)
        if thr <= 3:
            break
        thr = max(thr / 2, 3)
    if verbose and thr != threshold:
        tqdm.write(f"Detection threshold lowered to {thr:g} to reach enough sources")
    # rank by peak flux (robust brightness proxy for unsaturated point sources)
    good = sorted(good, key=lambda r: r.intensity_max, reverse=True)
    return np.array([r.centroid_weighted[::-1] for r in good])[0:nstars]


def _refine_wcs(prior_wcs, coords, all_radecs, tolerance_px=REFINE_TOL_PX):
    """Refine a WCS from a propagated prior, skipping the blind quad search.

    Projects the catalog into pixels with ``prior_wcs``, cross-matches the
    detected sources to it, and refits. Returns ``None`` (caller falls back to
    a blind solve) when too few stars match — e.g. after a large drift or a
    meridian flip.
    """
    xy = np.array(prior_wcs.world_to_pixel_values(all_radecs[:, 0], all_radecs[:, 1])).T
    matches = cross_match(coords, xy, tolerance=tolerance_px)
    if len(matches) < REFINE_MIN_STARS:
        return None
    i, j = matches.T
    return fit_wcs_from_points(
        (coords[i, 0], coords[i, 1]), SkyCoord(all_radecs[j], unit="deg")
    )


def _header_wcs_prior(header):
    """Celestial WCS already present in the header, or ``None``.

    Acquisition software often writes an approximate solution (good to a few
    pixels); it makes an excellent refine prior on fields where the blind quad
    search struggles (e.g. crowded galactic-plane fields).
    """
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            wcs = WCS(header)
    except Exception:
        return None
    return wcs if wcs.has_celestial else None


def _blind_solve(coords, all_radecs, ncatalog, file):
    """Blind WCS via twirl's quad matching; returns None on failure."""
    try:
        with suppress_output():
            return compute_wcs(coords, all_radecs[0:ncatalog], tolerance=10)
    except Exception as e:
        logger.error(f"Error occurred while plate-solving {file}: {e}")
        return None


def _wcs_quality_reason(wcs, coords, all_radecs, verbose=False):
    """Return (rms_total, n_matches, reason) — reason is None when the WCS
    passes the acceptance thresholds, else a human-readable failure string."""
    _, _, rms_total, n_matches = check_wcs_quality(
        wcs, coords, all_radecs, match_radius=3.0, verbose=verbose
    )
    if rms_total is None or n_matches / len(coords) < 0.3:
        return (
            rms_total,
            n_matches,
            (f"only {n_matches}/{len(coords)} sources matched (< 30%)"),
        )
    if rms_total > 2.0:
        return rms_total, n_matches, f"high RMS ({rms_total:.2f} arcsec)"
    return rms_total, n_matches, None


def _astrometry_scales(field_arcmin):
    """Astrometry.net index scales (a small set bracketing the field size), so
    only the relevant index files are loaded/downloaded rather than all 20."""
    import bisect

    n = len(_ASTROMETRY_SCALE_UPPER_ARCMIN)
    i = min(bisect.bisect_left(_ASTROMETRY_SCALE_UPPER_ARCMIN, field_arcmin), n - 1)
    return sorted({max(0, i - 1), i, min(n - 1, i + 1)})


def build_astrometry_solver(field_arcmin, cache_dir=None):
    """Build (once) an astrometry.net solver for fields of ~``field_arcmin``.

    The ``astrometry`` package (Linux/macOS only) is imported lazily and its
    index files are downloaded to ``cache_dir`` on first use. Raises a clear
    ``RuntimeError`` if the package is not installed.
    """
    try:
        import astrometry
    except ImportError as e:  # pragma: no cover - environment dependent
        raise RuntimeError(
            "The astrometry backend needs the 'astrometry' package "
            "(Linux/macOS only). Install it with `uv sync --extra astrometry`."
        ) from e
    cache_dir = Path(cache_dir) if cache_dir else DEFAULT_ASTROMETRY_CACHE
    cache_dir.mkdir(parents=True, exist_ok=True)
    series = getattr(astrometry, ASTROMETRY_SERIES)
    scales = set(_astrometry_scales(field_arcmin))
    logger.info(
        f"Loading astrometry.net index files (scales {sorted(scales)}) "
        f"from {cache_dir} (downloads on first use) ..."
    )
    return astrometry.Solver(
        series.index_files(cache_directory=str(cache_dir), scales=scales)
    )


def _astrometry_solve(
    solver, coords, ra_deg, dec_deg, pixel_scale_arcsec, radius_deg, file
):
    """Blind WCS via astrometry.net; returns an astropy WCS or None.

    The known pixel scale (±20%) and header pointing constrain the search, so
    it is both fast and robust — including on dense / saturated fields.
    """
    import astrometry

    try:
        solution = solver.solve(
            stars=[(float(x), float(y)) for x, y in coords],
            size_hint=astrometry.SizeHint(
                lower_arcsec_per_pixel=0.8 * pixel_scale_arcsec,
                upper_arcsec_per_pixel=1.2 * pixel_scale_arcsec,
            ),
            position_hint=astrometry.PositionHint(
                ra_deg=ra_deg, dec_deg=dec_deg, radius_deg=radius_deg
            ),
            solution_parameters=astrometry.SolutionParameters(),
        )
    except Exception as e:
        logger.error(f"Error occurred while plate-solving {file}: {e}")
        return None
    if not solution.has_match():
        return None
    return solution.best_match().astropy_wcs()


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
    """
    if len(filenames) == 0:
        print("No files to plate-solve")
        return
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
    nstars = args.nstars
    safe_mode = args.safe_mode
    verbose = args.verbose
    display = args.display
    interactive = args.interactive
    telescopes_path = args.telescopes

    if ("*" in filenames[0]) or ("?" in filenames[0]):
        from glob import glob

        filenames = sorted(glob(filenames[0]))
    if len(filenames) == 0:
        print("No file found with the given pattern")
        raise SystemExit(1)
    fits_platesolve(
        filenames,
        nstars=nstars,
        ncatalog=args.ncatalog,
        threshold=args.threshold,
        solver=args.solver,
        astrometry_cache=args.astrometry_cache,
        safe_mode=safe_mode,
        verbose=verbose,
        display=display,
        interactive=interactive,
        telescopes_path=telescopes_path,
    )


if __name__ == "__main__":
    cli()
