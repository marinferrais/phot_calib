"""Field geometry, Gaia catalog setup, and the blind-solve backends.

Two backends solve a frame with no usable prior: twirl's quad matching against
Gaia (default, no extra dependency; best on sparse fields) and astrometry.net
via the optional ``astrometry`` package (Linux/macOS only; far more robust on
dense / saturated fields, constrained by the known pixel scale and pointing).
"""

import contextlib
import logging
import os
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from tqdm.auto import tqdm
from twirl import compute_wcs, gaia_radecs
from twirl.geometry import sparsify

logger = logging.getLogger(__name__)

# --- plate-solving tuning ----------------------------------------------------
# Gaia query radius as a multiple of the image half-diagonal (the frame's
# circumscribing circle); >1 leaves margin for pointing error.
FOV_QUERY_MARGIN = 1.2
# Keep queried catalog stars within this multiple of the half-diagonal of the
# header pointing (rotation-independent footprint bound).
FOOTPRINT_MARGIN = 1.1
# Minimum separation (pixels) between kept catalog stars, to drop blends.
SPARSIFY_SEP_PX = 30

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


@contextlib.contextmanager
def suppress_output():
    """Silence the stdout/stderr chatter from eloy / twirl."""
    with open(os.devnull, "w") as devnull:
        with (
            contextlib.redirect_stdout(devnull),
            contextlib.redirect_stderr(devnull),
        ):
            yield


def field_geometry(data, header, obsparam):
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


def field_setup(data, header, obsparam, verbose=False):
    """Return the sparsified Gaia catalog covering the image footprint.

    The catalog is queried on the image *diagonal* (not just its width) so the
    corners of non-square frames are covered, then filtered to the footprint
    circle around the header pointing so that the brightest catalog stars are
    the ones actually on the frame.
    """
    center, pixel_scale, diagonal = field_geometry(data, header, obsparam)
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


def blind_solve(coords, all_radecs, ncatalog, file):
    """Blind WCS via twirl's quad matching; returns None on failure."""
    try:
        with suppress_output():
            return compute_wcs(coords, all_radecs[0:ncatalog], tolerance=10)
    except Exception as e:
        logger.error(f"Error occurred while plate-solving {file}: {e}")
        return None


def astrometry_scales(field_arcmin):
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
    scales = set(astrometry_scales(field_arcmin))
    logger.info(
        f"Loading astrometry.net index files (scales {sorted(scales)}) "
        f"from {cache_dir} (downloads on first use) ..."
    )
    return astrometry.Solver(
        series.index_files(cache_directory=str(cache_dir), scales=scales)
    )


def astrometry_solve(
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
