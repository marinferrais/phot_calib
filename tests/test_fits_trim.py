"""Tests for fits_trim, especially raw-data immutability."""

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from phot_calib.fits_trim import fits_trim


def _write_fits(path, shape=(10, 10)):
    data = np.arange(int(np.prod(shape)), dtype=np.float32).reshape(shape)
    fits.writeto(path, data, fits.Header(), overwrite=True)
    return data


def test_outdir_leaves_raw_untouched(tmp_path):
    raw = tmp_path / "raw.fits"
    _write_fits(raw, (10, 10))
    outdir = tmp_path / "datatrim"

    out = fits_trim(raw, [2, 2, 2, 2], outdir=outdir)

    # raw input is untouched: same shape, no TRIM stamp
    assert fits.getdata(raw).shape == (10, 10)
    assert "TRIM" not in fits.getheader(raw)
    # trimmed copy written to outdir with the right shape + provenance
    assert Path(out) == outdir / "raw.fits"
    assert fits.getdata(out).shape == (6, 6)
    out_hdr = fits.getheader(out)
    assert "TRIM" in out_hdr
    assert out_hdr["OLDNAME"] == str(raw)


def test_single_value_trim(tmp_path):
    raw = tmp_path / "img.fits"
    _write_fits(raw, (10, 10))
    out = fits_trim(raw, [2], outdir=tmp_path / "t")
    assert fits.getdata(out).shape == (6, 6)


def test_overwrite_in_place_and_idempotent(tmp_path):
    raw = tmp_path / "img.fits"
    _write_fits(raw, (10, 10))

    out = fits_trim(raw, [2], overwrite=True)
    assert Path(out) == raw
    assert fits.getdata(raw).shape == (6, 6)
    assert "TRIM" in fits.getheader(raw)

    # second call is a no-op (already trimmed) and returns the same path
    out2 = fits_trim(raw, [2], overwrite=True)
    assert Path(out2) == raw
    assert fits.getdata(raw).shape == (6, 6)


def test_default_writes_trim_suffix_copy(tmp_path):
    raw = tmp_path / "img.fits"
    _write_fits(raw, (10, 10))
    out = fits_trim(raw, [2])  # neither overwrite nor outdir
    assert Path(out) == tmp_path / "img_trim.fits"
    assert fits.getdata(raw).shape == (10, 10)  # raw untouched
    assert fits.getdata(out).shape == (6, 6)


def test_invalid_trim_length_raises(tmp_path):
    raw = tmp_path / "img.fits"
    _write_fits(raw, (10, 10))
    with pytest.raises(ValueError):
        fits_trim(raw, [1, 2, 3], outdir=tmp_path / "t")


def test_trim_shifts_wcs_reference_pixel(tmp_path):
    raw = tmp_path / "wcs.fits"
    data = np.zeros((10, 10), dtype=np.float32)
    h = fits.Header()
    h["CRPIX1"] = 100.0
    h["CRPIX2"] = 50.0
    fits.writeto(raw, data, h)

    out = fits_trim(raw, [2, 0, 3, 0], outdir=tmp_path / "t")

    hdr = fits.getheader(out)
    assert hdr["CRPIX1"] == 98.0  # shifted by the x-start trim
    assert hdr["CRPIX2"] == 47.0  # shifted by the y-start trim
