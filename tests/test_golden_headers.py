"""Golden-header regression: pin the resolved obsparam for each built-in
telescope from a representative header, so any registry change that would alter
how a real frame is interpreted is caught immediately.

Each header captures that instrument's real quirks: TRAPPIST stores RA/Dec as
sexagesimal strings and its calibration frames carry an empty TELESCOP; Robinson
is acquired with MaxIm DL, which reports INSTRUME as "ASI Camera (2)".
"""

import pytest
from astropy.io import fits

from phot_calib import registry
from phot_calib.registry import resolve_obsparam


@pytest.fixture(autouse=True)
def _no_user_config(monkeypatch, tmp_path):
    monkeypatch.delenv(registry.ENV_VAR, raising=False)
    monkeypatch.delenv(registry.MOPHOT_ENV_VAR, raising=False)
    monkeypatch.delenv(registry.SHARED_ENV_VAR, raising=False)
    monkeypatch.setattr(registry, "DEFAULT_USER_CONFIG", tmp_path / "none.toml")
    monkeypatch.setattr(registry, "MOPHOT_USER_CONFIG", tmp_path / "none_mophot.toml")
    monkeypatch.setattr(registry, "SHARED_USER_CONFIG", tmp_path / "no_such_shared.toml")
    registry.clear_cache()
    yield
    registry.clear_cache()


def _header(**cards):
    h = fits.Header()
    for key, value in cards.items():
        h[key.replace("_", "-")] = value
    return h


# One representative header per instrument, then the exact obsparam it must
# resolve to. Keeps the whole registry contract (resolution + projection) in a
# single readable table.
TRAPPIST_SOUTH = _header(
    TELESCOP="TRAPPIST",
    INSTRUME="FLI-New",
    IMAGETYP="Light Frame",
    RA="21 15 05.83",
    DEC="+30 12 00.0",
    READOUTM="1MHz",
)
TRAPPIST_NORTH_LIGHT = _header(
    TELESCOP="ACP->NTM",
    INSTRUME="Andor Tech",
    IMAGETYP="Light Frame",
    RA="21 15 05.83",
    DEC="+30 12 00.0",
)
TRAPPIST_NORTH_CALIB = _header(  # master/calib frames carry an EMPTY TELESCOP
    TELESCOP="",
    INSTRUME="Andor Tech",
    IMAGETYP="Bias Frame",
)
ROBINSON_MAXIM = _header(  # MaxIm DL reports a different INSTRUME
    TELESCOP="RCOS",
    INSTRUME="ASI Camera (2)",
    IMAGETYP="Light Frame",
    RA=150.0,
    DEC=20.0,
)

_SHARED_KEYWORDS = dict(
    image_type="IMAGETYP",
    binning=("XBINNING", "YBINNING"),
    extent=("NAXIS1", "NAXIS2"),
    ra="RA",
    dec="DEC",
    date_obs="DATE-OBS",
    object="OBJECT",
    filter="FILTER",
    exptime="EXPTIME",
    airmass="AIRMASS",
    ccd_temp="CCD-TEMP",
    saturated=52000,
    require_masters=("bias", "dark", "flat"),
)

GOLDEN = {
    "TRAPPIST-South": (
        TRAPPIST_SOUTH,
        dict(
            _SHARED_KEYWORDS,
            telescope="TRAPPIST",
            instrument="FLI-New",
            observatory_name="TRAPPIST-South",
            observatory_code="I40",
            observatory_abbrv="TS",
            px_scale=0.64,
            radec_separator=" ",
            trimB1=[16, 32, 24, 0],
            trimB2=[8, 16, 11, 0],
            readoutm="READOUTM",
        ),
    ),
    "TRAPPIST-North light": (
        TRAPPIST_NORTH_LIGHT,
        dict(
            _SHARED_KEYWORDS,
            telescope="ACP->NTM",
            instrument="Andor Tech",
            observatory_name="TRAPPIST-North",
            observatory_code="Z53",
            observatory_abbrv="TN",
            px_scale=0.60,
            radec_separator=" ",
            trimB1=[3, 0, 21, 21],
            trimB2=[1, 0, 10, 11],
        ),
    ),
    "TRAPPIST-North calib (empty TELESCOP)": (
        TRAPPIST_NORTH_CALIB,
        dict(observatory_abbrv="TN", observatory_code="Z53"),  # resolves via INSTRUME
    ),
    "Robinson (MaxIm)": (
        ROBINSON_MAXIM,
        dict(
            _SHARED_KEYWORDS,
            telescope="RCOS",
            instrument="ZWO ASI2600MM Pro",
            observatory_name="Robinson Observatory",
            observatory_code="W39",
            observatory_abbrv="RO",
            px_scale=0.186,
            radec_separator="XXX",
        ),
    ),
}


@pytest.mark.parametrize("name", list(GOLDEN), ids=list(GOLDEN))
def test_golden_obsparam(name):
    header, expected = GOLDEN[name]
    obs = resolve_obsparam(header)
    for key, value in expected.items():
        assert obs[key] == value, f"{name}: obsparam[{key!r}] = {obs.get(key)!r}"


def test_robinson_has_no_trim_or_readoutm():
    obs = resolve_obsparam(ROBINSON_MAXIM)
    assert "trimB1" not in obs and "trimB2" not in obs
    assert "readoutm" not in obs
