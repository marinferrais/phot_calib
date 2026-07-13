"""Backward-compatible shim for the telescope registry.

The registry now lives in :mod:`phot_calib.registry` (unified schema with
mophot, loaded from ``data/observatories.toml``). This module re-exports the
names the rest of the pipeline imports so existing ``from phot_calib.telescopes
import ...`` statements keep working. New code should import from
``phot_calib.registry`` directly.
"""

from phot_calib.registry import (  # noqa: F401
    DEFAULT_USER_CONFIG,
    ENV_VAR,
    IMAGETYP_TRANSLATIONS,
    INSTRUMENT_TRANSLATIONS,
    Registry,
    clear_cache,
    load_registry,
    normalize_imagetyp,
    resolve_obsparam,
)
