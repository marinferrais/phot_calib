"""Synthetic end-to-end night: a generated raw tree run through ``pc run``.

Frames carry a known injected signal (bias level, dark rate, uniform flat,
sky counts), so the test asserts the actual calibrated values — this is the
regression harness that makes restructuring provably behaviour-preserving
(DESIGN.md §12.1). Everything runs offline: a synthetic observatory comes from
a user registry override, rocks is disabled, plate-solving and video are off.
"""

import json

import numpy as np
import pytest
from astropy.io import ascii, fits
from photsuite_core import naming

from phot_calib import cli, logs, registry

OBS_TOML = """
[observatory.T99]
name = "Synthetic Observatory"
aliases = ["SynTel"]
instruments = ["SynCam"]
telescope = "SynTel"
instrument = "SynCam"
abbrv = "SY"
px_scale = 1.0
saturated = 60000
radec_separator = "XXX"
trim = { B1 = [2, 2, 2, 2] }
"""

BIAS = 100.0  # bias level (ADU)
DARK_RATE = 2.0  # dark current (ADU/s)
SKY = 4000.0  # light-frame signal above bias+dark (ADU)
SHAPE = (32, 32)  # raw size; the [2,2,2,2] trim leaves 28x28


def _write(path, value, imagetyp, date, time_s, exptime, filt=None, obj=None):
    h = fits.Header()
    h["TELESCOP"] = "SynTel"
    h["INSTRUME"] = "SynCam"
    h["IMAGETYP"] = imagetyp
    h["XBINNING"] = 1
    h["YBINNING"] = 1
    h["EXPTIME"] = exptime
    h["DATE-OBS"] = f"{date}T20:{time_s // 60:02d}:{time_s % 60:02d}"
    h["CCD-TEMP"] = -55.0
    if filt is not None:
        h["FILTER"] = filt
    if obj is not None:
        h["OBJECT"] = obj
        h["RA"] = 150.0
        h["DEC"] = 20.0
        h["AIRMASS"] = 1.1
    fits.writeto(path, np.full(SHAPE, value, dtype=np.float32), h)


def _make_night(night_dir, date, with_calibs=True, n_lights=3):
    """A raw night with 5 bias / 5 dark (10 s) / 5 R flats (5 s) and
    ``n_lights`` 60 s lights of a constant synthetic field."""
    night_dir.mkdir(parents=True)
    t = 0
    if with_calibs:
        for i in range(5):
            _write(night_dir / f"bias{i}.fits", BIAS, "Bias Frame", date, t, 0.0)
            t += 1
        for i in range(5):
            _write(
                night_dir / f"dark{i}.fits",
                BIAS + DARK_RATE * 10,
                "Dark Frame",
                date,
                t,
                10.0,
            )
            t += 1
        for i in range(5):
            _write(
                night_dir / f"flat{i}.fits",
                BIAS + DARK_RATE * 5 + 20000.0,
                "Flat Field",
                date,
                t,
                5.0,
                filt="R",
            )
            t += 1
    for i in range(n_lights):
        _write(
            night_dir / f"light{i}.fits",
            BIAS + DARK_RATE * 60 + SKY,
            "Light Frame",
            date,
            t,
            60.0,
            filt="R",
            obj="TestField",
        )
        t += 1


@pytest.fixture()
def synthetic_obs(tmp_path, monkeypatch):
    monkeypatch.setattr(naming, "rocks", None)  # hermetic: no name resolution
    monkeypatch.delenv(registry.ENV_VAR, raising=False)
    obs_toml = tmp_path / "observatories.toml"
    obs_toml.write_text(OBS_TOML)
    yield tmp_path, obs_toml
    logs.teardown()  # release the night log file handle (Windows)
    registry.clear_cache()


def test_full_night_then_master_reuse(synthetic_obs):
    root, obs_toml = synthetic_obs
    night1 = root / "obs" / "dataraw" / "20260304"
    _make_night(night1, "2026-03-04")

    assert cli.main(["run", "--no-video", "-t", str(obs_toml), str(night1)]) == 0

    calib1 = root / "obs" / "datacalib" / "20260304"
    # masters recover the injected constants, on the trimmed geometry
    mbias = fits.getdata(calib1 / "mbias_B1.fits")
    assert mbias.shape == (28, 28)
    assert np.allclose(mbias, BIAS)
    assert np.allclose(fits.getdata(calib1 / "mdark_B1.fits"), DARK_RATE)
    assert np.allclose(fits.getdata(calib1 / "mflat_R_B1.fits"), 1.0)

    # calibrated lights in the per-target folder recover the sky signal
    target_dir = calib1 / "TestField_SY_2026-03-04_R"
    lights = sorted(target_dir.glob("SY_*.fits"))
    assert len(lights) == 3
    for f in lights:
        assert np.allclose(fits.getdata(f), SKY)
        h = fits.getheader(f)
        assert "ZEROCOR" in h and "DARKCOR" in h and "FLATCOR" in h

    # the raw data was never touched (immutability contract)
    raw = fits.getheader(night1 / "light0.fits")
    assert "TRIM" not in raw and "ZEROCOR" not in raw
    # trimmed working copies went to the sibling datatrim tree
    assert (root / "obs" / "datatrim" / "20260304" / "light0.fits").is_file()

    # the master log stores portable relative paths and the year logs exist
    mcalibs = root / "obs" / "datacalib" / "SY_mcalibs.ecsv"
    assert "20260304/mbias_B1.fits" in mcalibs.read_text()
    assert (root / "obs" / "dataraw" / "SY_2026.ecsv").is_file()

    # --- manifest: every stage recorded as done ----------------------------
    manifest_path = calib1 / "manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["observatory"] == "SY"
    for stage in ("ingest", "trim", "masters", "calibrate", "report"):
        assert manifest["steps"][stage]["status"] == "done"
    assert "platesolve" not in manifest["steps"]  # not requested
    assert manifest["steps"]["calibrate"]["groups"][0]["n_frames"] == 3

    # --- night table: per-frame products, portable relative paths ----------
    tprod = ascii.read(calib1 / "SY_2026-03-04.ecsv", format="ecsv")
    if hasattr(tprod["file_calib"], "filled"):  # empty strings read back masked
        tprod["file_calib"] = tprod["file_calib"].filled("")
    light_rows = tprod[tprod["type"] == "LIGHT"]
    assert str(light_rows["filename"][0]).startswith("dataraw/20260304/")
    assert str(light_rows["file_trimmed"][0]).startswith("datatrim/20260304/")
    assert str(light_rows["file_calib"][0]).startswith(
        "datacalib/20260304/TestField_SY_2026-03-04_R/"
    )
    # calibration frames were not calibrated -> empty file_calib
    bias_rows = tprod[tprod["type"] == "BIAS"]
    assert str(bias_rows["file_calib"][0]).strip() == ""

    # --- re-run: the fresh manifest short-circuits the night ---------------
    stamp_before = manifest["updated"]
    assert cli.main(["run", "--no-video", "-t", str(obs_toml), str(night1)]) == 0
    manifest2 = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest2["updated"] == stamp_before  # nothing re-ran

    # --- pc status reads the manifest (from the dataraw night dir too) -----
    assert cli.main(["status", str(night1)]) == 0

    # --- --from report: masters and calibrate skipped, products reused -----
    assert (
        cli.main(["run", "--no-video", "--from", "report", "-t", str(obs_toml), str(night1)]) == 0
    )
    manifest3 = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest3["steps"]["masters"]["status"] == "skipped"
    assert manifest3["steps"]["calibrate"]["status"] == "skipped"
    assert manifest3["steps"]["report"]["status"] == "done"

    # --- night 2: lights only; masters must be reused from night 1 ---------
    night2 = root / "obs" / "dataraw" / "20260305"
    _make_night(night2, "2026-03-05", with_calibs=False)

    assert cli.main(["run", "--no-video", "-t", str(obs_toml), str(night2)]) == 0

    lights2 = sorted(
        (root / "obs" / "datacalib" / "20260305" / "TestField_SY_2026-03-05_R").glob("SY_*.fits")
    )
    assert len(lights2) == 3
    for f in lights2:
        assert np.allclose(fits.getdata(f), SKY)
        # provenance points at night 1's masters
        assert "mbias_B1.fits" in fits.getheader(f)["ZEROCOR"]


def test_batch_exit_code_reports_failed_night(synthetic_obs):
    root, obs_toml = synthetic_obs
    dataraw = root / "obs" / "dataraw"
    dataraw.mkdir(parents=True)
    listraw = dataraw / "listraw.txt"
    listraw.write_text("no_such_night\n")

    assert cli.main(["run", "--no-video", "-t", str(obs_toml), str(listraw)]) == 1


def test_stage_subcommands_run_one_stage_at_a_time(synthetic_obs):
    """The per-stage subcommands (§9): each runs its stage alone (ingest/trim
    re-run first where needed), reusing the earlier products from disk, and
    updates only its own manifest record."""
    root, obs_toml = synthetic_obs
    night = root / "obs" / "dataraw" / "20260304"
    _make_night(night, "2026-03-04")
    calib = root / "obs" / "datacalib" / "20260304"
    manifest_path = calib / "manifest.json"

    def steps():
        return json.loads(manifest_path.read_text(encoding="utf-8"))["steps"]

    # ingest alone: only ingest is recorded, nothing downstream ran
    assert cli.main(["ingest", "-t", str(obs_toml), str(night)]) == 0
    assert steps()["ingest"]["status"] == "done"
    assert "masters" not in steps()

    # masters alone (ingest + trim re-run first to rebuild the state)
    assert cli.main(["masters", "-t", str(obs_toml), str(night)]) == 0
    assert steps()["masters"]["status"] == "done"
    assert (calib / "mbias_B1.fits").is_file()
    assert "calibrate" not in steps()  # not touched by `pc masters`

    # calibrate alone: the three lights land in the per-target folder
    assert cli.main(["calibrate", "-t", str(obs_toml), str(night)]) == 0
    assert steps()["calibrate"]["status"] == "done"
    target_dir = calib / "TestField_SY_2026-03-04_R"
    assert len(list(target_dir.glob("SY_*.fits"))) == 3

    # report alone, with --no-video honoured on the stage subcommand
    assert cli.main(["report", "--no-video", "-t", str(obs_toml), str(night)]) == 0
    assert steps()["report"]["status"] == "done"
    assert steps()["report"]["metrics"]["video"] is False
