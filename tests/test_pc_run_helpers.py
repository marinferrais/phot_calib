"""Tests for pure helper functions in pc_run / fits_log."""

import logging

from astropy.io import fits
from astropy.table import Table
from astropy.time import Time

from phot_calib import pc_run
from phot_calib.fits_log import get_date


def test_get_date_assigns_morning_to_previous_night():
    # an evening exposure and the following early-morning one share a date
    assert get_date("2026-03-04T20:00:00") == "2026-03-04"
    assert get_date("2026-03-05T03:00:00") == "2026-03-04"
    # the next afternoon starts a new night
    assert get_date("2026-03-05T13:00:00") == "2026-03-05"


def _mcalib_table():
    t = Table()
    t["filename"] = ["old_bias.fits", "new_bias.fits"]
    t["type"] = ["BIAS", "BIAS"]
    t["bin"] = [1, 1]
    t["filter"] = ["", ""]
    t["jd_obs"] = [
        Time("2026-01-01T00:00:00", format="isot").jd,
        Time("2026-03-04T00:00:00", format="isot").jd,
    ]
    return t


def test_get_mcalib_picks_nearest_in_time():
    t = _mcalib_table()
    assert pc_run.get_mcalib(t, "BIAS", 1, "2026-03-04T00:00:00") == "new_bias.fits"


def test_get_mcalib_returns_none_without_match():
    t = _mcalib_table()
    assert pc_run.get_mcalib(t, "DARK", 1, "2026-03-04T00:00:00") is None


def test_get_mcalib_warns_when_master_is_stale(caplog):
    # keep only the far-away master so the nearest is old
    t = _mcalib_table()
    t = t[t["filename"] == "old_bias.fits"]
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        selected = pc_run.get_mcalib(
            t, "BIAS", 1, "2026-03-04T00:00:00", max_age_days=14
        )
    assert selected == "old_bias.fits"
    assert any("Nearest master BIAS" in r.message for r in caplog.records)


def test_get_mcalib_no_warning_when_master_is_fresh(caplog):
    t = _mcalib_table()
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        pc_run.get_mcalib(t, "BIAS", 1, "2026-03-04T00:00:00", max_age_days=14)
    assert not any("Nearest master" in r.message for r in caplog.records)


def test_edit_header_translates_imagetyp_and_stamps_provenance():
    h = fits.Header()
    h["IMAGETYP"] = "Bias Frame"
    out = pc_run.edit_header(h, n=5, mbias_file="mbias_B1.fits")
    assert out["IMAGETYP"] == "BIAS"
    assert out["NCOMBINE"] == 5
    assert "ZEROCOR" in out
