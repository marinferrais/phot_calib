"""Integration tests for fits_log with TRAPPIST-like headers.

TRAPPIST stores RA/Dec as sexagesimal strings and its calibration/master
frames carry an empty TELESCOP keyword; both broke fits_log historically.
"""

import numpy as np
from astropy.io import fits

from phot_calib.fits_log import fits_log


def _write_frame(path, imagetyp, telescop, filt="R"):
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
    h["DATE-OBS"] = "2026-06-15T22:06:03.970"
    h["OBJECT"] = "F2637"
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
