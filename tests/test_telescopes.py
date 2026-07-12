"""Tests for the telescope parameter loader."""

from pathlib import Path

import pytest
from astropy.io import fits

from phot_calib import telescopes
from phot_calib.telescopes import (
    get_telescope_parameters,
    normalize_imagetyp,
    resolve_obsparam,
)


@pytest.fixture(autouse=True)
def _isolate_user_config(monkeypatch, tmp_path):
    """Make sure tests never pick up a real ~/.config or env var."""
    monkeypatch.delenv(telescopes.ENV_VAR, raising=False)
    monkeypatch.setattr(
        telescopes, "DEFAULT_USER_CONFIG", tmp_path / "no_such_telescopes.toml"
    )


def _telescope_toml(name, **overrides):
    """A complete telescope table (validation rejects partial ones)."""
    values = {
        "telescope": "FOO",
        "instrument": "Bar",
        "observatory_name": "Foo Obs",
        "observatory_abbrv": "FO",
        "image_type": "IMAGETYP",
        "px_scale": 0.3,
        "binning": ["XBINNING", "YBINNING"],
        "extent": ["NAXIS1", "NAXIS2"],
        "ra": "RA",
        "dec": "DEC",
        "radec_separator": "XXX",
        "date_obs": "DATE-OBS",
        "object": "OBJECT",
        "filter": "FILTER",
        "exptime": "EXPTIME",
        "airmass": "AIRMASS",
        "ccd_temp": "CCD-TEMP",
    }
    values.update(overrides)
    lines = [f'["{name}"]']
    for key, val in values.items():
        if isinstance(val, str):
            lines.append(f'{key} = "{val}"')
        elif isinstance(val, list):
            items = ", ".join(f'"{v}"' for v in val)
            lines.append(f"{key} = [{items}]")
        else:
            lines.append(f"{key} = {val}")
    return "\n".join(lines) + "\n"


def test_builtins_present():
    params = get_telescope_parameters()
    assert "TRAPPIST FLI-New" in params
    assert "RCOS ZWO ASI2600MM Pro" in params
    # the empty-TELESCOP alias for TRAPPIST-North calib frames
    assert " Andor Tech" in params
    assert params["TRAPPIST FLI-New"]["px_scale"] == 0.64


def test_user_toml_merges_and_overrides(tmp_path):
    cfg = tmp_path / "telescopes.toml"
    cfg.write_text(
        _telescope_toml("FOO Bar")
        + _telescope_toml(
            "RCOS ZWO ASI2600MM Pro",
            observatory_name="Overridden",
            px_scale=0.999,
        )
    )
    params = get_telescope_parameters(cfg)

    # new user telescope is added, arrays stay indexable like the built-in tuples
    assert "FOO Bar" in params
    assert params["FOO Bar"]["binning"][0] == "XBINNING"
    # user table overrides the built-in of the same name
    assert params["RCOS ZWO ASI2600MM Pro"]["px_scale"] == 0.999
    # ... without mutating the module-level built-ins
    assert (
        telescopes.telescope_parameters["RCOS ZWO ASI2600MM Pro"]["px_scale"] == 0.186
    )


def test_env_var_discovery(tmp_path, monkeypatch):
    cfg = tmp_path / "from_env.toml"
    cfg.write_text(_telescope_toml("ENV Scope"))
    monkeypatch.setenv(telescopes.ENV_VAR, str(cfg))
    assert "ENV Scope" in get_telescope_parameters()


def test_explicit_path_takes_precedence_over_env(tmp_path, monkeypatch):
    env_cfg = tmp_path / "env.toml"
    env_cfg.write_text(_telescope_toml("ENV Scope"))
    arg_cfg = tmp_path / "arg.toml"
    arg_cfg.write_text(_telescope_toml("ARG Scope"))
    monkeypatch.setenv(telescopes.ENV_VAR, str(env_cfg))
    params = get_telescope_parameters(arg_cfg)
    assert "ARG Scope" in params
    assert "ENV Scope" not in params


def test_user_toml_missing_keys_raises(tmp_path):
    cfg = tmp_path / "incomplete.toml"
    cfg.write_text('["FOO Bar"]\nobservatory_name = "Foo Obs"\npx_scale = 0.3\n')
    with pytest.raises(ValueError, match=r"\[FOO Bar\].*missing required"):
        get_telescope_parameters(cfg)


def test_user_toml_bad_binning_raises(tmp_path):
    cfg = tmp_path / "badbin.toml"
    cfg.write_text(_telescope_toml("FOO Bar", binning=["XBINNING"]))
    with pytest.raises(ValueError, match="binning must list exactly two"):
        get_telescope_parameters(cfg)


def test_example_config_validates():
    example = Path(__file__).parents[1] / "setup" / "telescopes.example.toml"
    params = get_telescope_parameters(example)
    assert "MYTEL MyCamera" in params


def test_missing_explicit_path_raises():
    with pytest.raises(FileNotFoundError):
        get_telescope_parameters("definitely_not_here.toml")


def test_missing_env_var_path_raises(monkeypatch, tmp_path):
    monkeypatch.setenv(telescopes.ENV_VAR, str(tmp_path / "missing.toml"))
    with pytest.raises(FileNotFoundError):
        get_telescope_parameters()


def test_resolve_obsparam_translates_instrument():
    # Robinson acquired with MaxIm DL reports "ASI Camera (2)"
    h = fits.Header()
    h["TELESCOP"] = "RCOS"
    h["INSTRUME"] = "ASI Camera (2)"
    assert resolve_obsparam(h)["observatory_abbrv"] == "RO"


def test_resolve_obsparam_unknown_telescope_raises():
    h = fits.Header()
    h["TELESCOP"] = "NOPE"
    h["INSTRUME"] = "Nada"
    with pytest.raises(KeyError, match="No telescope parameters"):
        resolve_obsparam(h)


def test_normalize_imagetyp():
    assert normalize_imagetyp("Bias Frame") == "BIAS"
    assert normalize_imagetyp("EXPOSE") == "LIGHT"
    # canonical and unknown values pass through unchanged
    assert normalize_imagetyp("LIGHT") == "LIGHT"
    assert normalize_imagetyp("weird") == "weird"
