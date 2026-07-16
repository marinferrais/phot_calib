"""Observatory / instrument registry (unified with mophot's schema).

Central configuration for every telescope the pipeline supports. The bundled
``data/observatories.toml`` ships defaults; a user override file is deep-merged
ON TOP of it (key-by-key), so a user can add a whole new telescope *or* change
a single value of a built-in one without editing tracked code. The override
file is the first found of:

    1. an explicit path (``--telescopes`` / ``resolve_obsparam(path=...)``)
    2. the ``$PHOT_CALIB_TELESCOPES`` environment variable
    3. the ``$MOPHOT_OBSERVATORIES`` environment variable (shared with mophot)
    4. ``~/.config/phot_calib/observatories.toml``
    5. ``~/.config/mophot/observatories.toml`` (shared with mophot)

The schema mirrors mophot's ``observatories.toml`` (code-keyed observatory
blocks with ``aliases``, global ``[keywords]`` lookup lists, ``[bands]`` and
``[generic]``) and extends it with the calibration-specific keys phot_calib
needs (``abbrv``, ``px_scale``, ``saturated``, ``radec_separator``, ``trim``,
``instruments``). Because both loaders ignore unknown keys, one override file
can serve both pipelines — so phot_calib also reads mophot's env var and
default config location (3, 5) as fallbacks.

The rest of the pipeline consumes the registry through :func:`resolve_obsparam`,
which returns the legacy flat ``obsparam`` dict (concept -> header keyword or
constant) the modules already use.
"""

from __future__ import annotations

import functools
import os
from pathlib import Path

from photsuite_core.registry import (
    SHARED_ENV_VAR,
    SHARED_USER_CONFIG,
    bundled_observatories,
)
from photsuite_core.registry import deep_merge as _deep_merge
from photsuite_core.registry import read_toml as _read_toml

# the suite's single bundled registry (photsuite_core ships it)
_BUNDLED = bundled_observatories()

ENV_VAR = "PHOT_CALIB_TELESCOPES"
DEFAULT_USER_CONFIG = Path.home() / ".config" / "phot_calib" / "observatories.toml"

# The registry schema is unified with mophot's, so a single observatory config
# can serve both pipelines. After phot_calib's own inputs, the loader falls back
# to mophot's env var / default location (used if present — never an error, as
# it is mophot's variable, not a phot_calib typo).
MOPHOT_ENV_VAR = "MOPHOT_OBSERVATORIES"
MOPHOT_USER_CONFIG = Path.home() / ".config" / "mophot" / "observatories.toml"

# Keys every NEW observatory block must define (a deep-merge override of an
# existing block may be partial). A missing key would otherwise only surface as
# a KeyError hours into a run.
REQUIRED_OBSERVATORY_KEYS = ("name", "abbrv", "px_scale", "radec_separator")

#
# --- HEADER TRANSLATIONS -----------------------------------------------------
#
# Some acquisition softwares report a different INSTRUME than the canonical one.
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


#
# --- CONFIG LOADING ----------------------------------------------------------
#


def user_config_path(explicit=None):
    """Return the override-file path in effect (or None).

    Precedence:

    1. an explicit path;
    2. ``$PHOT_CALIB_TELESCOPES``;
    3. ``$MOPHOT_OBSERVATORIES`` (shared with mophot);
    4. ``$PHOTSUITE_OBSERVATORIES`` (suite-wide, honoured by every pipeline);
    5. ``~/.config/phot_calib/observatories.toml``;
    6. ``~/.config/mophot/observatories.toml`` (shared with mophot);
    7. ``~/.config/photsuite/observatories.toml`` (suite-wide).

    phot_calib's own inputs (1, 2) raise ``FileNotFoundError`` when they point
    at a missing file (likely a typo). The shared hooks (3, 4, 6) and the
    per-user default (5) are used only if present — a missing one is skipped,
    so one config file can serve several pipelines without any erroring on
    another's absence.
    """
    if explicit:
        p = Path(explicit).expanduser()
        if not p.is_file():
            raise FileNotFoundError(f"Telescope config not found: {p}")
        return p
    env = os.environ.get(ENV_VAR)
    if env:
        p = Path(env).expanduser()
        if not p.is_file():
            raise FileNotFoundError(f"{ENV_VAR} points to a missing file: {p}")
        return p
    # shared fallback: mophot's env var (soft — it is mophot's variable, not a
    # phot_calib typo, so a missing target is skipped rather than raised)
    mophot_env = os.environ.get(MOPHOT_ENV_VAR)
    if mophot_env and Path(mophot_env).expanduser().is_file():
        return Path(mophot_env).expanduser()
    # suite-wide env hook (soft, like mophot's), then the default config
    # files: package-specific ones first, the suite-wide one last
    shared_env = os.environ.get(SHARED_ENV_VAR)
    if shared_env and Path(shared_env).expanduser().is_file():
        return Path(shared_env).expanduser()
    for default in (DEFAULT_USER_CONFIG, MOPHOT_USER_CONFIG, SHARED_USER_CONFIG):
        if default.is_file():
            return default
    # a config at the pre-unification default location would otherwise be
    # silently ignored; tell the user their telescopes are not being loaded
    legacy = DEFAULT_USER_CONFIG.with_name("telescopes.toml")
    if legacy.is_file():
        import logging

        logging.getLogger(__name__).warning(
            f"Ignoring legacy telescope config {legacy}: the registry now uses "
            f"the mophot-unified schema at {DEFAULT_USER_CONFIG}. See "
            "setup/observatories.example.toml to migrate."
        )
    return None


def _validate_user_observatories(user_data, config_path, bundled):
    """Fail fast on a malformed user override.

    Only *new* observatory blocks (codes not already in the bundled registry)
    must be complete; a partial override of an existing block is allowed (that
    is the point of deep merge). Trim boxes must be 4-element lists.
    """
    bundled_codes = set(bundled.get("observatory", {}))
    for code, block in user_data.get("observatory", {}).items():
        if not isinstance(block, dict):
            raise ValueError(f"{config_path}: [observatory.{code}] must be a TOML table")
        if code not in bundled_codes:
            missing = [k for k in REQUIRED_OBSERVATORY_KEYS if k not in block]
            if missing:
                raise ValueError(
                    f"{config_path}: new observatory [observatory.{code}] is "
                    f"missing required key(s): {', '.join(missing)}. "
                    "See setup/observatories.example.toml for the full format."
                )
        for binning, box in block.get("trim", {}).items():
            if not isinstance(box, list) or len(box) != 4:
                raise ValueError(
                    f"{config_path}: [observatory.{code}] trim.{binning} must "
                    f"list four pixel offsets [x0, x1, y0, y1], got {box!r}"
                )
        if "require_masters" in block:
            bad = [m for m in block["require_masters"] if m not in ("bias", "dark", "flat")]
            if bad:
                raise ValueError(
                    f"{config_path}: [observatory.{code}] require_masters may only "
                    f"list 'bias', 'dark', 'flat'; got {bad!r}"
                )


@functools.lru_cache(maxsize=8)
def _build(bundled_str, user_str):
    """Cached registry build keyed by the (bundled, user) file paths."""
    data = _read_toml(bundled_str) if Path(bundled_str).is_file() else {}
    if user_str:
        user = _read_toml(user_str)
        _validate_user_observatories(user, user_str, bundled=data)
        _deep_merge(data, user)
    return Registry(data)


def load_registry(path=None):
    """Load the merged registry (bundled defaults + user override).

    Cached per resolved path pair; call :func:`clear_cache` in tests after
    writing a new override file at a path used before.
    """
    user = user_config_path(path)
    return _build(str(_BUNDLED), str(user) if user else None)


def clear_cache():
    """Drop the registry cache (needed when an override file changes on disk)."""
    _build.cache_clear()


#
# --- REGISTRY ----------------------------------------------------------------
#


class Registry:
    """Parsed observatory/instrument registry with typed accessors."""

    def __init__(self, data):
        self._data = data or {}
        self.observatories = self._data.get("observatory", {})
        self._keywords = self._data.get("keywords", {})
        self._bands = self._data.get("bands", {})
        # TELESCOP/OBSERVAT alias -> code, and INSTRUME -> code (the latter
        # resolves frames whose TELESCOP is empty, e.g. some calibration frames)
        self._alias_to_code = {}
        self._instrument_to_code = {}
        for code, block in self.observatories.items():
            for alias in block.get("aliases", []) or []:
                self._alias_to_code[str(alias)] = str(code)
            for instr in block.get("instruments", []) or []:
                self._instrument_to_code[str(instr)] = str(code)

    def keywords(self, group, code=None):
        """Ordered header keywords for ``group`` (e.g. 'date_obs', 'gain'),
        overridden by ``[observatory.<code>.keywords]`` when present."""
        if code:
            override = self.observatories.get(str(code), {}).get("keywords", {})
            if group in override:
                return list(override[group])
        return list(self._keywords.get(group, []))

    def _primary_keyword(self, group, code=None):
        """First header keyword for ``group`` (or None)."""
        kws = self.keywords(group, code)
        return kws[0] if kws else None

    def resolve_code(self, header):
        """IAU/MPC code for a FITS header, via the TELESCOP alias map, then the
        INSTRUME map (empty/unknown TELESCOP). Raises ``KeyError`` otherwise."""
        telescope = str(header.get("TELESCOP", "") or "").strip()
        instrument = str(header.get("INSTRUME", "") or "").strip()
        instrument = INSTRUMENT_TRANSLATIONS.get(instrument, instrument)
        if telescope and telescope in self._alias_to_code:
            return self._alias_to_code[telescope]
        if instrument in self._instrument_to_code:
            return self._instrument_to_code[instrument]
        known = ", ".join(sorted(self.observatories))
        raise KeyError(
            f"No telescope parameters for TELESCOP={telescope!r} "
            f"INSTRUME={instrument!r}. Known observatories: {known}"
        )

    def obsparam(self, header):
        """Legacy flat parameter dict for a FITS header (concept -> header
        keyword name or constant), the interface the pipeline modules use."""
        code = self.resolve_code(header)
        block = self.observatories[str(code)]
        # the unified suite registry also carries name<->code-only entries
        # (multi-night analysis sites); calibrating their frames needs the
        # full constant set, so fail with a message instead of a bare KeyError
        missing = [k for k in REQUIRED_OBSERVATORY_KEYS if k not in block]
        if missing:
            raise KeyError(
                f"Observatory {code} ({block.get('name', '?')}) is in the registry "
                f"but lacks calibration parameter(s): {', '.join(missing)}. Add them "
                "in your override file (see setup/observatories.example.toml)."
            )

        def kw(group):
            return self._primary_keyword(group, code)

        obs = {
            "telescope": block.get("telescope", ""),
            "instrument": block.get("instrument", ""),
            "observatory_name": block["name"],
            "observatory_code": str(code),
            "observatory_abbrv": block["abbrv"],
            "px_scale": block["px_scale"],
            "saturated": block.get("saturated"),
            "radec_separator": block["radec_separator"],
            "image_type": kw("image_type"),
            "binning": (kw("binning_x"), kw("binning_y")),
            "extent": (kw("naxis1"), kw("naxis2")),
            "ra": kw("ra"),
            "dec": kw("dec"),
            "date_obs": kw("date_obs"),
            "object": kw("object"),
            "filter": kw("filter"),
            "exptime": kw("exptime"),
            "airmass": kw("airmass"),
            "ccd_temp": kw("ccd_temp"),
        }
        # overscan trim boxes, one entry per binning (trimB1, trimB2, ...)
        for binning, box in block.get("trim", {}).items():
            obs[f"trim{binning}"] = list(box)
        # readout mode only where the instrument declares it (via a keywords
        # override); absent for instruments without a READOUTM keyword
        readoutm = kw("readoutm")
        if readoutm is not None:
            obs["readoutm"] = readoutm
        # which master frames must exist to calibrate this instrument; a missing
        # non-required master is treated as a no-op (bias 0 / dark 0 / flat 1),
        # so bias-less CMOS or flat-less workflows can calibrate. Default: all.
        obs["require_masters"] = tuple(block.get("require_masters", ("bias", "dark", "flat")))
        return obs


def resolve_obsparam(header, telescopes_path=None):
    """Return the telescope parameter dict matching a FITS header.

    Parameters
    ----------
    header : astropy.io.fits.Header
        Header holding the TELESCOP and INSTRUME keywords.
    telescopes_path : str or pathlib.Path, optional
        Path to a user telescope TOML config (overrides env var / default).

    Raises
    ------
    KeyError
        If no telescope matches, with the list of known observatories.
    """
    return load_registry(telescopes_path).obsparam(header)
