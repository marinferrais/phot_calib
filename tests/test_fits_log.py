"""Integration tests for fits_log with TRAPPIST-like headers.

TRAPPIST stores RA/Dec as sexagesimal strings and its calibration/master
frames carry an empty TELESCOP keyword; both broke fits_log historically.
"""

import numpy as np
import pytest
from astropy.io import ascii, fits

from phot_calib import naming
from phot_calib.fits_log import fits_log


@pytest.fixture(autouse=True)
def _offline_rocks(monkeypatch):
    # keep the suite hermetic: no real rocks lookups (which would download the
    # asteroid index). The one test that needs resolution installs its own fake.
    # Resolution lives in phot_calib.naming, so patch it there.
    monkeypatch.setattr(naming, "rocks", None)


class _FakeRocks:
    """Minimal stand-in for `rocks`: id(name) -> (resolved, number)."""

    def __init__(self, table):
        self._table = table

    def id(self, name):
        return self._table.get(str(name), (None, float("nan")))


def _write_frame(
    path, imagetyp, telescop, filt="R", date="2026-06-15T22:06:03.970", obj="F2637"
):
    data = np.ones((4, 4), dtype=np.float32)
    h = fits.Header()
    h["TELESCOP"] = telescop
    h["INSTRUME"] = "Andor Tech"  # -> built-in "<telescop> Andor Tech"
    h["IMAGETYP"] = imagetyp
    h["XBINNING"] = 2
    h["YBINNING"] = 2
    h["EXPTIME"] = 60.0
    h["FILTER"] = filt
    h["RA"] = "21 15 05.83"  # sexagesimal string (hours)
    h["DEC"] = "+30 12 00.0"  # sexagesimal string (deg)
    h["AIRMASS"] = 1.2
    h["CCD-TEMP"] = -74.7
    h["DATE-OBS"] = date
    h["OBJECT"] = obj
    fits.writeto(path, data, h, overwrite=True)


def test_fits_log_sexagesimal_radec_and_empty_telescope(tmp_path):
    night = tmp_path / "20260615"
    night.mkdir()
    # a master-like frame with empty TELESCOP plus a science frame with a real
    # one, mixed in the same directory (regardless of scan order)
    _write_frame(night / "mbias.fits", "Bias Frame", "", filt="")
    _write_frame(night / "light.fits", "Light Frame", "ACP->NTM", filt="R")

    t, logfile, obsparam, date = fits_log(night)

    # did not raise on sexagesimal RA/Dec nor on the empty TELESCOP
    assert obsparam["observatory_abbrv"] == "TN"
    assert len(t) == 2
    assert set(t["type"]) == {"BIAS", "LIGHT"}
    # the sexagesimal RA string is preserved (not forced through a float format)
    assert any("21 15 05.83" in str(v) for v in t["ra"])
    assert logfile.is_file()


def test_fits_log_tolerates_missing_metadata(tmp_path):
    # metadata keywords (CCD-TEMP, AIRMASS, OBJECT, ...) may be missing from
    # a header; the row gets a default instead of aborting the whole night
    night = tmp_path / "n"
    night.mkdir()
    _write_frame(night / "ok.fits", "Light Frame", "ACP->NTM")
    data = np.ones((4, 4), dtype=np.float32)
    h = fits.Header()
    h["TELESCOP"] = "ACP->NTM"
    h["INSTRUME"] = "Andor Tech"
    h["IMAGETYP"] = "Light Frame"
    h["XBINNING"] = 2
    h["YBINNING"] = 2
    h["FILTER"] = "R"
    h["DATE-OBS"] = "2026-06-15T23:00:00.000"
    fits.writeto(night / "bare.fits", data, h)

    t, *_ = fits_log(night)

    assert len(t) == 2
    bare = t[[str(f).endswith("bare.fits") for f in t["filename"]]]
    assert np.isnan(bare["ccd_temp"][0])
    assert np.isnan(bare["exptime"][0])
    assert bare["object"][0] == ""


def test_fits_log_matches_suffixes_case_insensitively(tmp_path):
    # .FITS / .FIT frames must be found on Linux too (glob patterns are
    # case-sensitive there)
    night = tmp_path / "n"
    night.mkdir()
    _write_frame(night / "lower.fits", "Light Frame", "ACP->NTM")
    _write_frame(night / "UPPER.FITS", "Light Frame", "ACP->NTM")
    _write_frame(night / "short.FIT", "Light Frame", "ACP->NTM")

    t, *_ = fits_log(night)

    assert len(t) == 3


def test_fits_log_searches_one_subfolder_deep_only(tmp_path):
    # frames in the night root and its immediate subfolders (per-target
    # calibrated dirs, AutoFlat) are logged; deeper trees belong to analysis
    # products (e.g. mophot_*/calib/) and must be ignored
    night = tmp_path / "20260709"
    night.mkdir()
    _write_frame(night / "root.fits", "Light Frame", "ACP->NTM")
    sub = night / "15624_TN_2026-07-09_R"
    sub.mkdir()
    _write_frame(sub / "sub.fits", "Light Frame", "ACP->NTM")
    deep = night / "mophot_15624" / "calib"
    deep.mkdir(parents=True)
    _write_frame(deep / "deep.fits", "Light Frame", "ACP->NTM")

    t, *_ = fits_log(night)

    assert len(t) == 2
    assert not any("deep.fits" in str(f) for f in t["filename"])
    assert any("sub.fits" in str(f) for f in t["filename"])


def test_year_log_accumulates_across_nights(tmp_path):
    # frames without PIERSIDE -> all-blank string column; with the old RST
    # year log this came back as int64 and crashed vstack on night two
    n1 = tmp_path / "20260615"
    n1.mkdir()
    _write_frame(n1 / "l1.fits", "Light Frame", "ACP->NTM")
    n2 = tmp_path / "20260616"
    n2.mkdir()
    _write_frame(
        n2 / "l2.fits", "Light Frame", "ACP->NTM", date="2026-06-16T22:06:03.970"
    )

    fits_log(n1)
    fits_log(n2)  # second night vstacks into the year log

    year_log = tmp_path / "TN_2026.ecsv"
    assert year_log.is_file()
    tall = ascii.read(year_log, format="ecsv")
    assert len(tall) == 2
    # the blank pierside column survived the round-trip as strings
    assert tall["pierside"].dtype.kind == "U"


def test_flats_only_night_stacks_onto_string_radec_year_log(tmp_path):
    # a flats-only night has no RA/Dec in its headers. On a sexagesimal
    # telescope the missing values must fall back to "" (string), not np.nan
    # (float), or the all-float ra/dec column cannot vstack onto the string
    # ra/dec of the year log built from science nights.
    n1 = tmp_path / "20260615"
    n1.mkdir()
    _write_frame(n1 / "light.fits", "Light Frame", "ACP->NTM")  # string RA/Dec

    n2 = tmp_path / "20260616"
    n2.mkdir()
    data = np.ones((4, 4), dtype=np.float32)
    for i in range(3):
        h = fits.Header()
        h["TELESCOP"] = "ACP->NTM"
        h["INSTRUME"] = "Andor Tech"
        h["IMAGETYP"] = "Flat Field"
        h["XBINNING"] = 2
        h["YBINNING"] = 2
        h["FILTER"] = "R"
        h["DATE-OBS"] = f"2026-06-16T05:0{i}:00.000"  # dawn flats, no RA/DEC
        fits.writeto(n2 / f"flat{i}.fits", data, h)

    fits_log(n1)
    t, *_ = fits_log(n2)  # flats-only night vstacks into the year log

    # missing RA/Dec became "" (string), matching the year log's dtype
    assert t["ra"].dtype.kind == "U"
    assert set(t["type"]) == {"FLAT"}

    year_log = tmp_path / "TN_2026.ecsv"
    tall = ascii.read(year_log, format="ecsv")
    assert len(tall) == 4
    assert tall["ra"].dtype.kind == "U"


def test_fits_log_resolves_number_and_name_for_science_frames(tmp_path, monkeypatch):
    # the number/name columns hold the rocks-resolved target; a calibration
    # frame is left blank (its OBJECT is not a minor planet)
    monkeypatch.setattr(naming, "rocks", _FakeRocks({"00466": ("Tisiphone", 466)}))
    night = tmp_path / "20260615"
    night.mkdir()
    _write_frame(night / "light.fits", "Light Frame", "ACP->NTM", obj="00466")
    _write_frame(night / "flat.fits", "Flat Field", "ACP->NTM", obj="00466")

    t, *_ = fits_log(night)

    light = t[t["type"] == "LIGHT"]
    assert light["object"][0] == "00466"  # raw OBJECT preserved
    assert light["number"][0] == "466"  # numbered -> its number
    assert light["name"][0] == "Tisiphone"  # resolved name
    # a calibration frame is not resolved even with the same OBJECT
    flat = t[t["type"] == "FLAT"]
    assert flat["number"][0] == ""
    assert flat["name"][0] == ""


def test_fits_log_resolves_from_instrume_when_telescop_absent(tmp_path):
    # some acquisition software writes no TELESCOP keyword at all; the
    # registry can resolve the observatory from INSTRUME alone, and fits_log
    # must be no stricter than the registry (it used to KeyError here)
    night = tmp_path / "20260615"
    night.mkdir()
    for name, typ in (("light.fits", "Light Frame"), ("bias.fits", "Bias Frame")):
        data = np.ones((4, 4), dtype=np.float32)
        h = fits.Header()
        h["INSTRUME"] = "Andor Tech"  # -> built-in Z53 / TN via `instruments`
        h["IMAGETYP"] = typ
        h["XBINNING"] = 2
        h["YBINNING"] = 2
        h["EXPTIME"] = 60.0
        h["FILTER"] = "R"
        h["DATE-OBS"] = "2026-06-15T22:06:03.970"
        h["OBJECT"] = "F2637"
        fits.writeto(night / name, data, h, overwrite=True)

    t, _, obsparam, _ = fits_log(night)

    assert len(t) == 2
    assert obsparam["observatory_abbrv"] == "TN"


def test_fits_log_empty_directory_raises_noframeserror(tmp_path):
    # the benign "nothing to log" case is a distinct exception, so callers
    # (the report stage) can tell it apart from a real ValueError such as a
    # mixed-telescope night
    from phot_calib.fits_log import NoFramesError

    empty = tmp_path / "20260615"
    empty.mkdir()
    with pytest.raises(NoFramesError):
        fits_log(empty)
    # backward compatible: it still IS a ValueError
    assert issubclass(NoFramesError, ValueError)
