"""Tests for the plate-solving helpers that don't require network access.

Covers source detection (saturation / shape rejection, adaptive threshold,
peak-flux ranking), the WCS refine-from-prior path, and the astrometry.net
backend dispatch (with the optional package mocked, since it is Linux/macOS
only and cannot build on Windows).
"""

import sys
import types
import warnings

import numpy as np
import pytest
from astropy.wcs import WCS

from phot_calib.solve.backends import (
    astrometry_scales,
    astrometry_solve,
    build_astrometry_solver,
)
from phot_calib.solve.detect import detect_sources
from phot_calib.solve.refine import (
    header_wcs_prior,
    refine_wcs,
    wcs_quality_reason,
)


def _block(img, r, c, size_r, size_c, value):
    img[r : r + size_r, c : c + size_c] = value
    return (r + (size_r - 1) / 2, c + (size_c - 1) / 2)  # (row, col) centroid


def test_detect_sources_rejects_saturated_and_elongated():
    img = np.zeros((200, 200), dtype=np.float32)
    # three clean round stars of decreasing peak
    a = _block(img, 48, 48, 5, 5, 500.0)  # brightest
    _block(img, 98, 98, 5, 5, 200.0)  # faintest
    c = _block(img, 148, 148, 5, 5, 300.0)  # middle
    # a saturated star and an elongated (non-stellar) streak: both rejected
    _block(img, 28, 148, 5, 5, 52000.0)  # saturated
    _block(img, 168, 38, 3, 12, 400.0)  # elongated streak

    obsparam = {"saturated": 52000}
    coords = detect_sources(img, obsparam, nstars=10, threshold=20)

    # only the three round, unsaturated stars survive
    assert len(coords) == 3
    # coords are (x, y) = (col, row); ranked by peak flux: A(500) > C(300) > B(200)
    assert coords[0] == pytest.approx([a[1], a[0]], abs=0.5)
    assert coords[1] == pytest.approx([c[1], c[0]], abs=0.5)


def test_detection_silences_only_the_eloy_deprecation(monkeypatch):
    """eloy's binary_opening notice (scikit-image >= 0.26) is silenced, any
    other warning from the detection still shows."""
    from phot_calib.solve.detect import detection

    real = detection.stars_detection

    def noisy(*args, **kwargs):
        warnings.warn(
            "`binary_opening` is deprecated since version 0.26 and will "
            "be removed in version 0.28.",
            FutureWarning,
            stacklevel=1,
        )
        warnings.warn("something else", FutureWarning, stacklevel=1)
        return real(*args, **kwargs)

    monkeypatch.setattr(detection, "stars_detection", noisy)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        img = np.zeros((200, 200), dtype=np.float32)
        for k in range(8):  # enough sources: one detection pass
            _block(img, 20 + 20 * k, 20 + 20 * k, 5, 5, 200.0 + 10 * k)
        coords = detect_sources(img, {}, nstars=8, threshold=20)
    assert len(coords) == 8
    assert [str(w.message) for w in caught] == ["something else"]


def test_detect_sources_caps_at_nstars():
    img = np.zeros((200, 200), dtype=np.float32)
    for i in range(6):
        _block(img, 20 + i * 25, 20 + i * 25, 5, 5, 100.0 + i)
    coords = detect_sources(img, {}, nstars=3, threshold=20)
    assert len(coords) == 3


def _make_wcs(crpix=(100.0, 100.0), crval=(150.0, 30.0), scale_deg=2e-4):
    w = WCS(naxis=2)
    w.wcs.crpix = list(crpix)
    w.wcs.crval = list(crval)
    w.wcs.cdelt = [-scale_deg, scale_deg]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    return w


def _catalog(true_wcs, n=12, seed=1):
    rng = np.random.default_rng(seed)
    px = rng.uniform(20, 200, size=(n, 2))  # (x, y) pixel positions
    ra, dec = true_wcs.wcs_pix2world(px[:, 0], px[:, 1], 0)
    return px, np.column_stack([ra, dec])


def test_refine_wcs_recovers_from_small_shift():
    true_wcs = _make_wcs()
    coords, all_radecs = _catalog(true_wcs)
    # prior is offset by ~2.8 px (< REFINE_TOL_PX): refine should recover it
    prior = _make_wcs(crpix=(102.0, 102.0))

    refined = refine_wcs(prior, coords, all_radecs)

    assert refined is not None
    x, y = refined.wcs_world2pix(all_radecs[:, 0], all_radecs[:, 1], 0)
    recovered = np.column_stack([x, y])
    assert np.allclose(recovered, coords, atol=0.5)


def test_refine_wcs_returns_none_when_prior_too_far():
    true_wcs = _make_wcs()
    coords, all_radecs = _catalog(true_wcs)
    # prior offset by ~140 px: no sources match, caller should fall back to blind
    prior = _make_wcs(crpix=(200.0, 200.0))
    assert refine_wcs(prior, coords, all_radecs) is None


def test_header_wcs_prior_extracts_celestial_wcs():
    header = _make_wcs().to_header()
    prior = header_wcs_prior(header)
    assert prior is not None
    assert prior.has_celestial


def test_header_wcs_prior_none_without_wcs():
    from astropy.io import fits

    header = fits.Header()
    header["EXPTIME"] = 60.0
    assert header_wcs_prior(header) is None


def test_refine_from_header_wcs_prior_recovers_solution():
    # an approximate header WCS a couple of pixels off (a typical telescope
    # solution) is a good enough prior to skip the blind solve entirely
    true_wcs = _make_wcs()
    coords, all_radecs = _catalog(true_wcs)
    header = _make_wcs(crpix=(102.0, 102.0)).to_header()

    prior = header_wcs_prior(header)
    refined = refine_wcs(prior, coords, all_radecs)

    assert refined is not None
    _, n_matches, reason = wcs_quality_reason(refined, coords, all_radecs)
    assert reason is None
    assert n_matches == len(coords)


def test_wcs_quality_reason_passes_for_consistent_wcs():
    true_wcs = _make_wcs()
    coords, all_radecs = _catalog(true_wcs)
    rms, n_matches, reason = wcs_quality_reason(true_wcs, coords, all_radecs)
    assert reason is None
    assert n_matches == len(coords)
    assert rms < 0.1


def test_wcs_quality_reason_flags_wrong_wcs():
    true_wcs = _make_wcs()
    coords, all_radecs = _catalog(true_wcs)
    # a WCS pointing elsewhere on the sky: sources land nowhere near the catalog
    wrong = _make_wcs(crval=(200.0, -10.0))
    _, n_matches, reason = wcs_quality_reason(wrong, coords, all_radecs)
    assert reason is not None
    assert n_matches == 0


# --- astrometry.net backend (package mocked) ---------------------------------


class _Match:
    def __init__(self, wcs):
        self._wcs = wcs

    def astropy_wcs(self):
        return self._wcs


class _Solution:
    def __init__(self, wcs):
        self._wcs = wcs

    def has_match(self):
        return self._wcs is not None

    def best_match(self):
        return _Match(self._wcs)


class _StubSolver:
    def __init__(self, solution=None, exc=None):
        self._sol = solution
        self._exc = exc
        self.calls = []

    def solve(self, stars, size_hint, position_hint, solution_parameters):
        self.calls.append((stars, size_hint, position_hint))
        if self._exc is not None:
            raise self._exc
        return self._sol


def _fake_astrometry_module():
    m = types.ModuleType("astrometry")

    class SizeHint:
        def __init__(self, lower_arcsec_per_pixel, upper_arcsec_per_pixel):
            self.lo = lower_arcsec_per_pixel
            self.hi = upper_arcsec_per_pixel

    class PositionHint:
        def __init__(self, ra_deg, dec_deg, radius_deg):
            self.ra, self.dec, self.radius = ra_deg, dec_deg, radius_deg

    class SolutionParameters:
        def __init__(self, **kw):
            pass

    class Solver:
        def __init__(self, index_files):
            self.index_files = index_files

    class _Series:
        def index_files(self, cache_directory, scales):
            return ("idx", sorted(scales), cache_directory)

    m.SizeHint = SizeHint
    m.PositionHint = PositionHint
    m.SolutionParameters = SolutionParameters
    m.Solver = Solver
    m.series_5200 = _Series()
    return m


@pytest.fixture
def fake_astrometry(monkeypatch):
    m = _fake_astrometry_module()
    monkeypatch.setitem(sys.modules, "astrometry", m)
    return m


def test_astrometry_scales_brackets_field():
    assert astrometry_scales(22) == [5, 6, 7]
    assert astrometry_scales(1.0) == [0, 1]  # below the smallest index
    assert astrometry_scales(5000) == [18, 19]  # above the largest index


def test_astrometry_solve_returns_wcs_and_passes_hints(fake_astrometry):
    true_wcs = _make_wcs()
    coords, _ = _catalog(true_wcs)
    solver = _StubSolver(_Solution(true_wcs))
    wcs = astrometry_solve(solver, coords, 150.0, 30.0, 1.28, 1.0, "f.fits")
    assert wcs is true_wcs
    _, size_hint, pos_hint = solver.calls[0]
    # size hint brackets the known pixel scale by +-20%
    assert size_hint.lo == pytest.approx(0.8 * 1.28)
    assert size_hint.hi == pytest.approx(1.2 * 1.28)
    assert (pos_hint.ra, pos_hint.dec, pos_hint.radius) == (150.0, 30.0, 1.0)


def test_astrometry_solve_returns_none_without_match(fake_astrometry):
    coords, _ = _catalog(_make_wcs())
    solver = _StubSolver(_Solution(None))
    assert astrometry_solve(solver, coords, 1.0, 2.0, 1.0, 1.0, "f.fits") is None


def test_astrometry_solve_swallows_solver_error(fake_astrometry, caplog):
    import logging

    coords, _ = _catalog(_make_wcs())
    solver = _StubSolver(exc=RuntimeError("boom"))
    with caplog.at_level(logging.ERROR, logger="phot_calib"):
        assert astrometry_solve(solver, coords, 1.0, 2.0, 1.0, 1.0, "f.fits") is None
    assert any("boom" in r.message for r in caplog.records)


def test_build_astrometry_solver_uses_bracketing_scales(fake_astrometry, tmp_path):
    solver = build_astrometry_solver(field_arcmin=22, cache_dir=tmp_path)
    # the Solver was built from series_5200 index files at the bracketing scales
    assert solver.index_files == ("idx", [5, 6, 7], str(tmp_path))


def test_build_astrometry_solver_missing_package(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "astrometry", None)  # -> ImportError
    with pytest.raises(RuntimeError, match="astrometry"):
        build_astrometry_solver(22, tmp_path)
