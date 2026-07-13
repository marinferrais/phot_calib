"""WCS refinement from priors, quality gating, and header WCS hygiene."""

import logging
import re
import warnings

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.wcs.utils import fit_wcs_from_points
from tqdm.auto import tqdm
from twirl.match import cross_match

logger = logging.getLogger(__name__)

# Pixel radius used to cross-match a frame against a propagated prior WCS.
REFINE_TOL_PX = 5.0
# Minimum matched stars required to trust a refine (vs. a fresh blind solve).
REFINE_MIN_STARS = 6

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


def strip_wcs_keywords(header):
    """Delete any existing WCS / SIP distortion keywords from ``header`` in
    place, so a freshly written solution is the header's only WCS."""
    for key in list(header):
        if _WCS_KEY_RE.match(key):
            del header[key]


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
        tqdm.write(f"RMS total       : {rms_total:.3f} arcsec")
        tqdm.write(
            f"Max residual    : {np.sqrt(delta_ra**2 + delta_dec**2).max():.3f} arcsec"
        )

    return rms_ra, rms_dec, rms_total, n_matches


def refine_wcs(prior_wcs, coords, all_radecs, tolerance_px=REFINE_TOL_PX):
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


def header_wcs_prior(header):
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


def wcs_quality_reason(wcs, coords, all_radecs, verbose=False):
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
