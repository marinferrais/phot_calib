"""Telescope parameters.

This module holds the *built-in* telescope definitions and a loader that merges
in *user-defined* telescopes from an external TOML file, so users can add their
own observatories without editing (and conflicting on `git pull`) tracked code.

User telescopes are looked up, in order of precedence:
  1. an explicit path passed to ``get_telescope_parameters(path=...)``
     (e.g. the ``--telescopes`` CLI option);
  2. the ``PHOT_CALIB_TELESCOPES`` environment variable;
  3. ``~/.config/phot_calib/telescopes.toml``.

A user TOML table fully defines (or overrides) one telescope. See
``setup/telescopes.example.toml`` for the format.
"""

import os
import tomllib
from pathlib import Path

#
# --- BUILT-IN TELESCOPES -----------------------------------------------------
#

trappist_south_param = {
    "telescope": "TRAPPIST",  # telescope keyword
    "instrument": "FLI-New",  # instrument keyword
    "observatory_name": "TRAPPIST-South",  # observatory denomination
    "observatory_code": "I40",  # MPC observatory code
    "observatory_abbrv": "TS",  # observatory name abbreviation
    "image_type": "IMAGETYP",  # image type kw
    "trimB1": [16, 32, 24, 0],  # image trim B1 [x1,x2,y1,y2]
    "trimB2": [8, 16, 11, 0],  # image trim B2 [x1,x2,y1,y2]
    "saturated": 52000,  # saturation level in ADU
    "px_scale": 0.64,  # pixel size (arcsec) in binning 1x1
    "binning": ("XBINNING", "YBINNING"),
    # binning in x/y, '_blankN' denotes that both axes
    # are listed in one keyword, sep. by blanks
    "extent": ("NAXIS1", "NAXIS2"),  # N_pixels in x/y
    "ra": "RA",  # telescope pointing, RA
    "dec": "DEC",  # telescope pointin, Dec
    "radec_separator": " ",  # RA/Dec hms separator, use 'XXX' if already in degrees
    "date_obs": "DATE-OBS",  # obs date/time keyword
    "object": "OBJECT",  # object name keyword
    "filter": "FILTER",  # filter keyword
    "exptime": "EXPTIME",  # exposure time keyword (s)
    "airmass": "AIRMASS",  # airmass keyword
    "ccd_temp": "CCD-TEMP",  # ccd temperatrue keyword
    "readoutm": "READOUTM",  # readout mode kw
}


trappist_north_param = {
    "telescope": "ACP->NTM",  # telescope keyword
    "instrument": "Andor Tech",  # instrument keyword
    "observatory_name": "TRAPPIST-North",  # observatory denomination
    "observatory_code": "Z53",  # MPC observatory code
    "observatory_abbrv": "TN",  # observatory name abbreviation
    "image_type": "IMAGETYP",  # image type kw
    "trimB1": [3, 0, 21, 21],  # image trim B1 [x1,x2,y1,y2]
    "trimB2": [1, 0, 10, 11],  # image trim B2 [x1,x2,y1,y2]
    "saturated": 52000,  # saturation level in ADU
    "px_scale": 0.60,  # pixel size (arcsec) in binning 1x1
    "binning": ("XBINNING", "YBINNING"),
    # binning in x/y, '_blankN' denotes that both axes
    # are listed in one keyword, sep. by blanks
    "extent": ("NAXIS1", "NAXIS2"),  # N_pixels in x/y
    "ra": "RA",  # telescope pointing, RA
    "dec": "DEC",  # telescope pointin, Dec
    "radec_separator": " ",  # RA/Dec hms separator, use 'XXX' if already in degrees
    "date_obs": "DATE-OBS",  # obs date/time keyword
    "object": "OBJECT",  # object name keyword
    "filter": "FILTER",  # filter keyword
    "exptime": "EXPTIME",  # exposure time keyword (s)
    "airmass": "AIRMASS",  # airmass keyword
    "ccd_temp": "CCD-TEMP",  # ccd temperatrue keyword
}


robinson_param = {
    "telescope": "RCOS",  # telescope keyword
    "instrument": "ZWO ASI2600MM Pro",  # instrument keyword
    "observatory_name": "Robinson Observatory",  # observatory denomination
    "observatory_code": "W39",  # MPC observatory code
    "observatory_abbrv": "RO",  # observatory name abbreviation
    "image_type": "IMAGETYP",  # image type kw
    #'trim' : [11,1034,1,1024], # image trim (python indexing), to not trim use None
    "px_scale": 0.186,  # pixel size (arcsec) in binning 1x1
    "saturated": 52000,  # saturation level in ADU
    "binning": ("XBINNING", "YBINNING"),
    # binning in x/y, '_blankN' denotes that both axes
    # are listed in one keyword, sep. by blanks
    "extent": ("NAXIS1", "NAXIS2"),  # N_pixels in x/y
    "ra": "RA",  # telescope pointing, RA
    "dec": "DEC",  # telescope pointin, Dec
    "radec_separator": "XXX",  # RA/Dec hms separator, use 'XXX' if already in degrees
    "date_obs": "DATE-OBS",  # obs date/time keyword
    "object": "OBJECT",  # object name keyword
    "filter": "FILTER",  # filter keyword
    "exptime": "EXPTIME",  # exposure time keyword (s)
    "airmass": "AIRMASS",  # airmass keyword
    "ccd_temp": "CCD-TEMP",  # ccd temperatrue keyword
}

# Mapping from "<TELESCOP> <INSTRUME>" (as found in FITS headers) to parameters.
telescope_parameters = {
    "TRAPPIST FLI-New": trappist_south_param,
    "ACP->NTM Andor Tech": trappist_north_param,
    " Andor Tech": trappist_north_param,  # TN calibs frame have empty telescope kw
    "RCOS ZWO ASI2600MM Pro": robinson_param,
    "Robinson ZWO ASI2600MM Pro": robinson_param,
}

#
# --- HEADER TRANSLATIONS -----------------------------------------------------
#
# Shared by all pipeline modules so the fixes are applied consistently
# (fits_log, fits_platesolve, pc_run).

# Some acquisition softwares report a different INSTRUME than the one used in
# ``telescope_parameters`` keys.
INSTRUMENT_TRANSLATIONS = {
    "ASI Camera (2)": "ZWO ASI2600MM Pro",  # Robinson with MaxIm DL
}

# Raw IMAGETYP header values -> canonical BIAS / DARK / FLAT / LIGHT.
IMAGETYP_TRANSLATIONS = {
    "Bias Frame": "BIAS",
    "Dark Frame": "DARK",
    "Flat Field": "FLAT",
    "Light Frame": "LIGHT",
    "EXPOSE": "LIGHT",
}


def normalize_imagetyp(value):
    """Translate a raw IMAGETYP header value to BIAS/DARK/FLAT/LIGHT.

    Unknown values are returned unchanged.
    """
    return IMAGETYP_TRANSLATIONS.get(value, value)


def resolve_obsparam(header, telescopes_path=None):
    """Return the telescope parameter dict matching a FITS header.

    Applies ``INSTRUMENT_TRANSLATIONS`` before the lookup so all modules
    resolve headers identically.

    Parameters
    ----------
    header : astropy.io.fits.Header
        Header holding the TELESCOP and INSTRUME keywords.
    telescopes_path : str or pathlib.Path, optional
        Path to a user telescope TOML config (overrides env var / default).

    Raises
    ------
    KeyError
        If no telescope matches, with the list of known telescopes.
    """
    params = get_telescope_parameters(telescopes_path)
    telescope = header["TELESCOP"]
    instrument = header["INSTRUME"]
    instrument = INSTRUMENT_TRANSLATIONS.get(instrument, instrument)
    key = f"{telescope} {instrument}"
    try:
        return params[key]
    except KeyError:
        known = ", ".join(sorted(repr(k) for k in params))
        raise KeyError(
            f"No telescope parameters for {key!r}. Known telescopes: {known}"
        ) from None


#
# --- USER CONFIG LOADER ------------------------------------------------------
#

ENV_VAR = "PHOT_CALIB_TELESCOPES"
DEFAULT_USER_CONFIG = Path.home() / ".config" / "phot_calib" / "telescopes.toml"

# Keys every telescope table must define (see setup/telescopes.example.toml);
# a missing key would otherwise only surface as a KeyError hours into a run.
REQUIRED_TELESCOPE_KEYS = (
    "telescope",
    "instrument",
    "observatory_name",
    "observatory_abbrv",
    "image_type",
    "px_scale",
    "binning",
    "extent",
    "ra",
    "dec",
    "radec_separator",
    "date_obs",
    "object",
    "filter",
    "exptime",
    "airmass",
    "ccd_temp",
)


def _validate_user_telescopes(user_params, config_path):
    """Fail fast on an incomplete user telescope table."""
    for name, table in user_params.items():
        if not isinstance(table, dict):
            raise ValueError(
                f"{config_path}: [{name}] must be a TOML table "
                '(e.g. ["MYTEL MyCamera"])'
            )
        missing = [key for key in REQUIRED_TELESCOPE_KEYS if key not in table]
        if missing:
            raise ValueError(
                f"{config_path}: telescope table [{name}] is missing required "
                f"key(s): {', '.join(missing)}. "
                "See setup/telescopes.example.toml for the full format."
            )
        for key in ("binning", "extent"):
            if len(table[key]) != 2:
                raise ValueError(
                    f"{config_path}: [{name}] {key} must list exactly two "
                    f"header keywords (x, y), got {table[key]!r}"
                )


def _resolve_user_config(path=None):
    """Return the Path of the user telescope config, or None if none is set.

    An explicit ``path`` or the ``PHOT_CALIB_TELESCOPES`` env var that points to
    a missing file raises ``FileNotFoundError`` (likely a typo); the default
    location is silently ignored when absent.
    """
    if path:
        p = Path(path).expanduser()
        if not p.is_file():
            raise FileNotFoundError(f"Telescope config not found: {p}")
        return p
    env = os.environ.get(ENV_VAR)
    if env:
        p = Path(env).expanduser()
        if not p.is_file():
            raise FileNotFoundError(f"{ENV_VAR} points to a missing file: {p}")
        return p
    if DEFAULT_USER_CONFIG.is_file():
        return DEFAULT_USER_CONFIG
    return None


def get_telescope_parameters(path=None):
    """Return built-in telescope parameters merged with user-defined ones.

    Parameters
    ----------
    path : str or pathlib.Path, optional
        Explicit path to a user TOML config (e.g. from ``--telescopes``).

    Returns
    -------
    dict
        Mapping ``"<TELESCOP> <INSTRUME>" -> parameter dict``. User telescopes
        override built-ins on key collision.
    """
    params = {key: dict(value) for key, value in telescope_parameters.items()}
    config = _resolve_user_config(path)
    if config is not None:
        with open(config, "rb") as f:
            user_params = tomllib.load(f)
        _validate_user_telescopes(user_params, config)
        params.update(user_params)
    return params
