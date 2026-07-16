"""Tests for the observatory registry (phot_calib.registry, via the
phot_calib.telescopes shim)."""

from pathlib import Path

import pytest
from astropy.io import fits

from phot_calib import registry
from phot_calib.telescopes import (
    load_registry,
    normalize_imagetyp,
    resolve_obsparam,
)


@pytest.fixture(autouse=True)
def _isolate_user_config(monkeypatch, tmp_path):
    """Never pick up a real ~/.config or env var (phot_calib's or mophot's),
    and start from a clean registry cache so an override written in one test is
    not served stale."""
    monkeypatch.delenv(registry.ENV_VAR, raising=False)
    monkeypatch.delenv(registry.MOPHOT_ENV_VAR, raising=False)
    monkeypatch.delenv(registry.SHARED_ENV_VAR, raising=False)
    monkeypatch.setattr(registry, "DEFAULT_USER_CONFIG", tmp_path / "no_such_observatories.toml")
    monkeypatch.setattr(registry, "MOPHOT_USER_CONFIG", tmp_path / "no_such_mophot.toml")
    monkeypatch.setattr(registry, "SHARED_USER_CONFIG", tmp_path / "no_such_shared.toml")
    registry.clear_cache()
    yield
    registry.clear_cache()


def _header(telescop, instrume="Andor Tech"):
    h = fits.Header()
    h["TELESCOP"] = telescop
    h["INSTRUME"] = instrume
    return h


# --- built-ins ---------------------------------------------------------------


def test_builtins_present():
    obs = load_registry().observatories
    assert set(obs) >= {"I40", "Z53", "W39"}
    # TRAPPIST-South resolves with its px scale and abbreviation
    p = resolve_obsparam(_header("TRAPPIST", "FLI-New"))
    assert p["observatory_abbrv"] == "TS"
    assert p["px_scale"] == 0.64


def test_resolve_trappist_north_light_and_calib():
    # science frame carries the real TELESCOP
    assert resolve_obsparam(_header("ACP->NTM"))["observatory_abbrv"] == "TN"
    # calibration/master frames carry an EMPTY TELESCOP: resolve via INSTRUME
    assert resolve_obsparam(_header("", "Andor Tech"))["observatory_abbrv"] == "TN"


def test_resolve_obsparam_translates_instrument():
    # Robinson acquired with MaxIm DL reports "ASI Camera (2)"
    assert resolve_obsparam(_header("RCOS", "ASI Camera (2)"))["observatory_abbrv"] == "RO"


def test_resolve_obsparam_unknown_telescope_raises():
    with pytest.raises(KeyError, match="No telescope parameters"):
        resolve_obsparam(_header("NOPE", "Nada"))


def test_obsparam_shape_trim_and_readoutm():
    ts = resolve_obsparam(_header("TRAPPIST", "FLI-New"))
    # TRAPPIST-South declares per-binning trim boxes and a readout-mode keyword
    assert ts["trimB1"] == [16, 32, 24, 0]
    assert ts["trimB2"] == [8, 16, 11, 0]
    assert ts["readoutm"] == "READOUTM"
    assert ts["binning"] == ("XBINNING", "YBINNING")
    assert ts["date_obs"] == "DATE-OBS"

    ro = resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"))
    # Robinson has no overscan trim and no readout-mode keyword
    assert "trimB1" not in ro
    assert "readoutm" not in ro
    assert ro["radec_separator"] == "XXX"


def test_normalize_imagetyp():
    assert normalize_imagetyp("Bias Frame") == "BIAS"
    assert normalize_imagetyp("EXPOSE") == "LIGHT"
    # canonical and unknown values pass through unchanged
    assert normalize_imagetyp("LIGHT") == "LIGHT"
    assert normalize_imagetyp("weird") == "weird"


# --- user override (deep merge) ----------------------------------------------


_NEW_OBSERVATORY = """
[observatory.XYZ]
name = "My Observatory"
aliases = ["MyTel"]
instruments = ["MyCamera"]
telescope = "MyTel"
instrument = "MyCamera"
abbrv = "MO"
px_scale = 0.3
saturated = 60000
radec_separator = "XXX"
"""


def test_user_toml_adds_new_observatory(tmp_path):
    cfg = tmp_path / "observatories.toml"
    cfg.write_text(_NEW_OBSERVATORY)
    p = resolve_obsparam(_header("MyTel", "MyCamera"), telescopes_path=cfg)
    assert p["observatory_abbrv"] == "MO"
    assert p["px_scale"] == 0.3


def test_user_toml_partial_override_of_builtin(tmp_path):
    # change a single value of a built-in block; everything else falls back
    cfg = tmp_path / "observatories.toml"
    cfg.write_text("[observatory.W39]\npx_scale = 0.19\n")
    p = resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"), telescopes_path=cfg)
    assert p["px_scale"] == 0.19
    assert p["observatory_abbrv"] == "RO"  # untouched key falls back to bundled
    # the bundled registry is not mutated
    registry.clear_cache()
    assert resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"))["px_scale"] == 0.186


def test_user_toml_missing_keys_raises(tmp_path):
    cfg = tmp_path / "observatories.toml"
    cfg.write_text('[observatory.XYZ]\nname = "Incomplete"\npx_scale = 0.3\n')
    with pytest.raises(ValueError, match=r"observatory.XYZ.*missing required"):
        resolve_obsparam(_header("MyTel", "MyCamera"), telescopes_path=cfg)


def test_user_toml_bad_trim_raises(tmp_path):
    cfg = tmp_path / "observatories.toml"
    cfg.write_text("[observatory.W39]\ntrim = { B1 = [1, 2, 3] }\n")
    with pytest.raises(ValueError, match="trim.B1 must"):
        resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"), telescopes_path=cfg)


def test_env_var_discovery(tmp_path, monkeypatch):
    cfg = tmp_path / "from_env.toml"
    cfg.write_text(_NEW_OBSERVATORY)
    monkeypatch.setenv(registry.ENV_VAR, str(cfg))
    assert resolve_obsparam(_header("MyTel", "MyCamera"))["observatory_abbrv"] == "MO"


def test_explicit_path_takes_precedence_over_env(tmp_path, monkeypatch):
    env_cfg = tmp_path / "env.toml"
    env_cfg.write_text("[observatory.W39]\npx_scale = 0.111\n")
    arg_cfg = tmp_path / "arg.toml"
    arg_cfg.write_text("[observatory.W39]\npx_scale = 0.222\n")
    monkeypatch.setenv(registry.ENV_VAR, str(env_cfg))
    p = resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"), telescopes_path=arg_cfg)
    assert p["px_scale"] == 0.222


def test_missing_explicit_path_raises():
    with pytest.raises(FileNotFoundError):
        resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"), telescopes_path="nope.toml")


def test_missing_env_var_path_raises(monkeypatch, tmp_path):
    monkeypatch.setenv(registry.ENV_VAR, str(tmp_path / "missing.toml"))
    with pytest.raises(FileNotFoundError):
        resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"))


def test_mophot_env_var_shared_fallback(tmp_path, monkeypatch):
    # with no phot_calib config, fall back to mophot's env var: one file serves
    # both pipelines (the schema is unified)
    cfg = tmp_path / "mophot_observatories.toml"
    cfg.write_text(_NEW_OBSERVATORY)
    monkeypatch.setenv(registry.MOPHOT_ENV_VAR, str(cfg))
    assert resolve_obsparam(_header("MyTel", "MyCamera"))["observatory_abbrv"] == "MO"


def test_mophot_default_config_shared_fallback(tmp_path, monkeypatch):
    cfg = tmp_path / "mophot_home.toml"
    cfg.write_text("[observatory.W39]\npx_scale = 0.5\n")
    monkeypatch.setattr(registry, "MOPHOT_USER_CONFIG", cfg)
    registry.clear_cache()
    assert resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"))["px_scale"] == 0.5


def test_phot_calib_config_wins_over_mophot(tmp_path, monkeypatch):
    # phot_calib's own env var takes precedence over mophot's shared fallback
    phot = tmp_path / "phot.toml"
    phot.write_text("[observatory.W39]\npx_scale = 0.111\n")
    mophot = tmp_path / "mophot.toml"
    mophot.write_text("[observatory.W39]\npx_scale = 0.999\n")
    monkeypatch.setenv(registry.ENV_VAR, str(phot))
    monkeypatch.setenv(registry.MOPHOT_ENV_VAR, str(mophot))
    assert resolve_obsparam(_header("RCOS", "ZWO ASI2600MM Pro"))["px_scale"] == 0.111


def test_missing_mophot_env_is_skipped_not_raised(tmp_path, monkeypatch):
    # a stale MOPHOT_OBSERVATORIES must not make phot_calib error (it is
    # mophot's variable); it falls through to the built-in registry
    monkeypatch.setenv(registry.MOPHOT_ENV_VAR, str(tmp_path / "gone.toml"))
    assert resolve_obsparam(_header("TRAPPIST", "FLI-New"))["observatory_abbrv"] == "TS"


def test_example_config_validates():
    example = Path(__file__).parents[1] / "setup" / "observatories.example.toml"
    # the example overrides W39 and adds XYZ; both must load and resolve
    assert (
        resolve_obsparam(_header("MyTel", "MyCamera"), telescopes_path=example)["observatory_abbrv"]
        == "MO"
    )
