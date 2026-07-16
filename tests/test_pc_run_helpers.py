"""Tests for pure helper functions in pc_run / fits_log."""

import logging
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time

from phot_calib import naming, pc_run
from phot_calib.fits_log import get_date


def test_get_date_assigns_morning_to_previous_night():
    # an evening exposure and the following early-morning one share a date
    assert get_date("2026-03-04T20:00:00") == "2026-03-04"
    assert get_date("2026-03-05T03:00:00") == "2026-03-04"
    # the next afternoon starts a new night
    assert get_date("2026-03-05T13:00:00") == "2026-03-05"


def _mcalib_table(tmp_path):
    # the logged masters exist on disk (get_mcalib validates that)
    names = ["old_bias.fits", "new_bias.fits"]
    for name in names:
        (tmp_path / name).touch()
    t = Table()
    t["filename"] = [str(tmp_path / name) for name in names]
    t["type"] = ["BIAS", "BIAS"]
    t["bin"] = [1, 1]
    t["filter"] = ["", ""]
    t["jd_obs"] = [
        Time("2026-01-01T00:00:00", format="isot").jd,
        Time("2026-03-04T00:00:00", format="isot").jd,
    ]
    return t


def test_get_mcalib_picks_nearest_in_time(tmp_path):
    t = _mcalib_table(tmp_path)
    selected = pc_run.get_mcalib(t, "BIAS", 1, "2026-03-04T00:00:00")
    assert selected == str(tmp_path / "new_bias.fits")


def test_get_mcalib_returns_none_without_match(tmp_path):
    t = _mcalib_table(tmp_path)
    assert pc_run.get_mcalib(t, "DARK", 1, "2026-03-04T00:00:00") is None


def test_get_mcalib_warns_when_master_is_stale(tmp_path, caplog):
    # keep only the far-away master so the nearest is old
    t = _mcalib_table(tmp_path)
    t = t[t["filename"] == str(tmp_path / "old_bias.fits")]
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        selected = pc_run.get_mcalib(
            t, "BIAS", 1, "2026-03-04T00:00:00", max_age_days=14
        )
    assert selected == str(tmp_path / "old_bias.fits")
    assert any("Nearest master BIAS" in r.message for r in caplog.records)


def test_get_mcalib_no_warning_when_master_is_fresh(tmp_path, caplog):
    t = _mcalib_table(tmp_path)
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        pc_run.get_mcalib(t, "BIAS", 1, "2026-03-04T00:00:00", max_age_days=14)
    assert not any("Nearest master" in r.message for r in caplog.records)


def test_get_mcalib_skips_masters_missing_on_disk(tmp_path, caplog):
    # the nearest master was deleted: fall through to the next-nearest one
    t = _mcalib_table(tmp_path)
    (tmp_path / "new_bias.fits").unlink()
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        selected = pc_run.get_mcalib(
            t, "BIAS", 1, "2026-03-04T00:00:00", max_age_days=1000
        )
    assert selected == str(tmp_path / "old_bias.fits")
    assert any("missing on disk" in r.message for r in caplog.records)


def test_get_mcalib_all_masters_missing_returns_none(tmp_path, caplog):
    t = _mcalib_table(tmp_path)
    (tmp_path / "old_bias.fits").unlink()
    (tmp_path / "new_bias.fits").unlink()
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        selected = pc_run.get_mcalib(t, "BIAS", 1, "2026-03-04T00:00:00")
    assert selected is None
    assert any("All master BIAS" in r.message for r in caplog.records)


def test_edit_header_translates_imagetyp_and_stamps_provenance():
    h = fits.Header()
    h["IMAGETYP"] = "Bias Frame"
    out = pc_run.edit_header(h, n=5, mbias_file="mbias_B1.fits")
    assert out["IMAGETYP"] == "BIAS"
    assert out["NCOMBINE"] == 5
    assert "ZEROCOR" in out


_MCALIB_COLS = dict(
    names=(
        "filename",
        "date_obs",
        "jd_obs",
        "bin",
        "type",
        "filter",
        "ccd_temp",
        "naxis1",
        "naxis2",
    ),
    dtype=(
        "U200",
        "U30",
        "float64",
        "int64",
        "U10",
        "U10",
        "float64",
        "int64",
        "int64",
    ),
)


def _master_header(readoutm=None):
    h = fits.Header()
    h["DATE-OBS"] = "2026-03-04T00:00:00"
    h["XBINNING"] = 2
    h["IMAGETYP"] = "Bias Frame"
    h["CCD-TEMP"] = -60.0
    h["NAXIS1"] = 10
    h["NAXIS2"] = 10
    if readoutm is not None:
        h["READOUTM"] = readoutm
    return h


_OBSPARAM = {
    "date_obs": "DATE-OBS",
    "binning": ("XBINNING", "YBINNING"),
    "image_type": "IMAGETYP",
    "ccd_temp": "CCD-TEMP",
    "filter": "FILTER",
}


def test_update_mcalibs_backfills_readoutm_column(caplog):
    # log created before the config gained a readoutm key
    t = Table(**_MCALIB_COLS)
    obsparam = dict(_OBSPARAM, readoutm="READOUTM")
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        t = pc_run.update_mcalibs(t, "mbias_B2.fits", _master_header("2MHz"), obsparam)
    assert "readoutm" in t.colnames
    assert t["readoutm"][0] == "2MHz"
    assert any("readoutm" in r.message for r in caplog.records)


def test_update_mcalibs_survives_removed_readoutm_key():
    # log has a readoutm column but the config no longer defines one
    names = _MCALIB_COLS["names"] + ("readoutm",)
    dtypes = _MCALIB_COLS["dtype"] + ("U10",)
    t = Table(names=names, dtype=dtypes)
    t = pc_run.update_mcalibs(t, "mbias_B2.fits", _master_header(), _OBSPARAM)
    assert t["readoutm"][0] == ""


def test_get_mcalib_rejects_shape_mismatch(tmp_path, caplog):
    t = _mcalib_table(tmp_path)
    t["naxis1"] = [2048, 2048]
    t["naxis2"] = [2048, 2048]
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        selected = pc_run.get_mcalib(
            t, "BIAS", 1, "2026-03-04T00:00:00", naxis=(1024, 1024)
        )
    assert selected is None
    assert any("none match the science frame size" in r.message for r in caplog.records)


def test_get_mcalib_prefers_matching_shape(tmp_path):
    t = _mcalib_table(tmp_path)
    # the nearest-in-time master has the wrong size; the older one matches
    t["naxis1"] = [1024, 2048]
    t["naxis2"] = [1024, 2048]
    selected = pc_run.get_mcalib(
        t, "BIAS", 1, "2026-03-04T00:00:00", naxis=(1024, 1024), max_age_days=1000
    )
    assert selected == str(tmp_path / "old_bias.fits")


def _science_table():
    t = Table()
    t["filename"] = ["light.fits"]
    t["filter"] = ["R"]
    t["bin"] = [2]
    t["date_obs"] = ["2026-03-04T00:00:00"]
    t["naxis1"] = [100]
    t["naxis2"] = [100]
    return t


def test_calibration_sequence_missing_mcalibs_log(tmp_path, caplog):
    # first-ever night with only science frames: no mcalibs log exists yet
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        files = pc_run.calibration_sequence(
            _science_table(), {}, tmp_path / "none_mcalibs.ecsv", tmp_path
        )
    assert files == []
    assert any("no master calibration log" in r.message for r in caplog.records)


def test_calibration_sequence_migrates_legacy_rst_log(tmp_path, caplog):
    # only a legacy RST .log exists (all-filter rows: the column comes back
    # unmasked, which historically crashed on `.mask`)
    tm = Table()
    tm["filename"] = ["mflat_R_B2.fits"]
    tm["date_obs"] = ["2026-03-04T00:00:00"]
    tm["jd_obs"] = [Time("2026-03-04T00:00:00", format="isot").jd]
    tm["bin"] = [2]
    tm["type"] = ["FLAT"]
    tm["filter"] = ["R"]
    tm["ccd_temp"] = [-60.0]
    tm["naxis1"] = [100]
    tm["naxis2"] = [100]
    tm.write(tmp_path / "XX_mcalibs.log", format="ascii.rst")

    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        files = pc_run.calibration_sequence(
            _science_table(), {}, tmp_path / "XX_mcalibs.ecsv", tmp_path
        )

    # no bias/dark in the log -> strict policy skip, but no crash
    assert files == []
    assert any("no master" in r.message for r in caplog.records)


def test_read_mcalibs_migrates_legacy_rst(tmp_path):
    tm = Table()
    tm["filename"] = ["mbias_B2.fits", "mflat_R_B2.fits"]
    tm["jd_obs"] = [2461000.5, 2461000.6]
    tm["bin"] = [2, 2]
    tm["type"] = ["BIAS", "FLAT"]
    tm["filter"] = ["", "R"]  # blank comes back masked from RST
    tm.write(tmp_path / "XX_mcalibs.log", format="ascii.rst")

    t = pc_run.read_mcalibs(tmp_path / "XX_mcalibs.ecsv")

    assert t is not None
    # masked "no filter" entries are normalized to empty strings
    assert list(t["filter"]) == ["", "R"]


def test_read_mcalibs_returns_none_without_any_log(tmp_path):
    assert pc_run.read_mcalibs(tmp_path / "XX_mcalibs.ecsv") is None


def test_run_nights_isolates_failures(monkeypatch, caplog):
    processed = []

    def fake_main(dir_dataraw, **kwargs):
        processed.append(dir_dataraw.name)
        if dir_dataraw.name == "bad":
            raise ValueError("boom")

    monkeypatch.setattr(pc_run, "main", fake_main)
    nights = [Path("good1"), Path("bad"), Path("good2")]
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        failed = pc_run.run_nights(nights)

    # the failing night is logged and skipped, the others still run
    assert processed == ["good1", "bad", "good2"]
    assert failed == ["bad"]
    assert any("1/3 night(s) failed" in r.message for r in caplog.records)


def test_calibration_sequence_calibrates_with_ecsv_log(tmp_path):
    # full happy path: masters on disk + ECSV log -> calibrated light frame
    shape = (10, 10)
    jd = Time("2026-03-04T00:00:00", format="isot").jd
    masters = {
        "mbias_B2.fits": (np.full(shape, 100.0, dtype=np.float32), "BIAS", ""),
        "mdark_B2.fits": (np.full(shape, 1.0, dtype=np.float32), "DARK", ""),
        "mflat_R_B2.fits": (np.ones(shape, dtype=np.float32), "FLAT", "R"),
    }
    tm = Table(
        names=(
            "filename",
            "date_obs",
            "jd_obs",
            "bin",
            "type",
            "filter",
            "ccd_temp",
            "naxis1",
            "naxis2",
        ),
        dtype=(
            "U200",
            "U30",
            "float64",
            "int64",
            "U10",
            "U10",
            "float64",
            "int64",
            "int64",
        ),
    )
    for name, (data, typ, filt) in masters.items():
        path = tmp_path / name
        fits.writeto(path, data)
        tm.add_row([str(path), "2026-03-04T00:00:00", jd, 2, typ, filt, -60.0, 10, 10])
    logfile = tmp_path / "XX_mcalibs.ecsv"
    tm.write(logfile, format="ascii.ecsv")

    light = tmp_path / "light.fits"
    h = fits.Header()
    h["IMAGETYP"] = "Light Frame"
    h["EXPTIME"] = 60.0
    h["DATE-OBS"] = "2026-03-04T00:10:00"
    h["FILTER"] = "R"
    fits.writeto(light, np.full(shape, 5000.0, dtype=np.float32), h)

    t = _science_table()
    t["filename"] = [str(light)]
    t["date_obs"] = ["2026-03-04T00:10:00"]
    t["naxis1"] = [10]
    t["naxis2"] = [10]
    obsparam = {
        "observatory_abbrv": "XX",
        "exptime": "EXPTIME",
        "date_obs": "DATE-OBS",
        "filter": "FILTER",
    }
    outdir = tmp_path / "out"
    outdir.mkdir()

    files = pc_run.calibration_sequence(t, obsparam, logfile, outdir)

    assert len(files) == 1
    calib = fits.getdata(files[0])
    # (5000 - (1 adu/s * 60 s + bias 100)) / flat 1 = 4840
    assert np.allclose(calib, 4840.0)


def test_calibration_sequence_optional_bias(tmp_path):
    # a bias-less CMOS workflow: no master bias, but require_masters excludes it,
    # so the group calibrates with bias treated as 0 (eloy call unchanged)
    shape = (10, 10)
    jd = Time("2026-03-04T00:00:00", format="isot").jd
    masters = {
        "mdark_B2.fits": (np.full(shape, 1.0, dtype=np.float32), "DARK", ""),
        "mflat_R_B2.fits": (np.ones(shape, dtype=np.float32), "FLAT", "R"),
    }
    tm = Table(**_MCALIB_COLS)
    for name, (data, typ, filt) in masters.items():
        path = tmp_path / name
        fits.writeto(path, data)
        tm.add_row([str(path), "2026-03-04T00:00:00", jd, 2, typ, filt, -60.0, 10, 10])
    logfile = tmp_path / "XX_mcalibs.ecsv"
    tm.write(logfile, format="ascii.ecsv")

    light = tmp_path / "light.fits"
    h = fits.Header()
    h["IMAGETYP"] = "Light Frame"
    h["EXPTIME"] = 60.0
    h["DATE-OBS"] = "2026-03-04T00:10:00"
    h["FILTER"] = "R"
    fits.writeto(light, np.full(shape, 5000.0, dtype=np.float32), h)

    t = _science_table()
    t["filename"] = [str(light)]
    t["date_obs"] = ["2026-03-04T00:10:00"]
    t["naxis1"] = [10]
    t["naxis2"] = [10]
    obsparam = {
        "observatory_abbrv": "XX",
        "exptime": "EXPTIME",
        "date_obs": "DATE-OBS",
        "filter": "FILTER",
        "require_masters": ("dark", "flat"),  # no separate bias
    }
    outdir = tmp_path / "out"
    outdir.mkdir()

    files = pc_run.calibration_sequence(t, obsparam, logfile, outdir)

    assert len(files) == 1
    calib = fits.getdata(files[0])
    # (5000 - (1 adu/s * 60 s + bias 0)) / flat 1 = 4940
    assert np.allclose(calib, 4940.0)
    # the absent bias is not stamped as provenance
    assert "ZEROCOR" not in fits.getheader(files[0])
    assert "DARKCOR" in fits.getheader(files[0])


def test_calibration_sequence_still_strict_by_default(tmp_path, caplog):
    # without require_masters, a missing bias still skips the group (unchanged)
    shape = (10, 10)
    jd = Time("2026-03-04T00:00:00", format="isot").jd
    tm = Table(**_MCALIB_COLS)
    for name, typ, filt in (
        ("mdark_B2.fits", "DARK", ""),
        ("mflat_R_B2.fits", "FLAT", "R"),
    ):
        path = tmp_path / name
        fits.writeto(path, np.ones(shape, dtype=np.float32))
        tm.add_row([str(path), "2026-03-04T00:00:00", jd, 2, typ, filt, -60.0, 10, 10])
    logfile = tmp_path / "XX_mcalibs.ecsv"
    tm.write(logfile, format="ascii.ecsv")

    t = _science_table()
    t["naxis1"] = [10]
    t["naxis2"] = [10]
    obsparam = {
        "observatory_abbrv": "XX",
        "exptime": "EXPTIME",
        "date_obs": "DATE-OBS",
        "filter": "FILTER",
    }
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        files = pc_run.calibration_sequence(t, obsparam, logfile, tmp_path / "out")
    assert files == []
    assert any("no master bias" in r.message for r in caplog.records)


class _FakeRocks:
    """Stand-in for the optional `rocks` dependency so target-name tests stay
    offline. `id(name)` returns (resolved, number); unknown names get
    (None, nan), matching rocks' behaviour for an unresolvable designation."""

    def __init__(self, table):
        self._table = table

    def id(self, name):
        return self._table.get(str(name), (None, float("nan")))


def test_target_dirname_numbered_uses_number(monkeypatch):
    # the OBJECT header carries a zero-padded number; rocks resolves it
    monkeypatch.setattr(naming, "rocks", _FakeRocks({"00466": ("Tisiphone", 466)}))
    assert pc_run.target_dirname("00466") == "466"


def test_target_dirname_unnumbered_strips_space(monkeypatch):
    # unnumbered object: keep the provisional designation, drop the space
    monkeypatch.setattr(
        naming, "rocks", _FakeRocks({"2005 GN59": ("2005 GN59", float("nan"))})
    )
    assert pc_run.target_dirname("2005 GN59") == "2005GN59"


def test_target_dirname_comet_strips_leading_zeros(monkeypatch):
    # the comet branch never consults rocks
    monkeypatch.setattr(naming, "rocks", _FakeRocks({}))
    assert pc_run.target_dirname("0010P") == "10P"


def test_target_dirname_unresolved_falls_back_to_object(monkeypatch):
    # a target rocks cannot identify (e.g. a GRB) keeps its raw OBJECT string
    monkeypatch.setattr(naming, "rocks", _FakeRocks({}))
    assert pc_run.target_dirname("GRB260706A") == "GRB260706A"


def test_target_dirname_without_rocks(monkeypatch):
    # rocks not installed: non-comet targets fall back to the raw OBJECT
    monkeypatch.setattr(naming, "rocks", None)
    assert pc_run.target_dirname("00466") == "00466"
    assert pc_run.target_dirname("0010P") == "10P"  # comet branch still works


def test_update_mcalibs_never_truncates_long_paths():
    # a path longer than the legacy fixed U200 width must round-trip intact
    # (update_mcalibs vstacks so string columns widen to the data)
    t = Table(**_MCALIB_COLS)
    long_path = "d" * 250 + "/mbias_B2.fits"
    t = pc_run.update_mcalibs(t, long_path, _master_header(), _OBSPARAM)
    assert t["filename"][0] == long_path


def test_make_mcalibs_warns_when_darks_unusable_without_bias(tmp_path, caplog):
    # >= nmin darks but no master bias anywhere: the darks cannot be stacked,
    # and the fallback to the master log must be said out loud, not silent
    from phot_calib.steps.masters import make_mcalibs

    traw = Table(
        {
            "filename": [f"dark{i}.fits" for i in range(5)],
            "date_obs": ["2026-03-04T00:00:00"] * 5,
            "bin": [2] * 5,
            "type": ["DARK"] * 5,
            "filter": [""] * 5,
            "naxis1": [10] * 5,
            "naxis2": [10] * 5,
        }
    )
    with caplog.at_level(logging.WARNING, logger="phot_calib"):
        make_mcalibs(traw, {}, tmp_path / "XX_mcalibs.ecsv", tmp_path, nmin=5)
    assert any("no master bias" in r.message.lower() for r in caplog.records)
