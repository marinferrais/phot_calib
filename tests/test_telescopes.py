"""Tests for the telescope parameter loader."""

import pytest

from phot_calib import telescopes
from phot_calib.telescopes import get_telescope_parameters


@pytest.fixture(autouse=True)
def _isolate_user_config(monkeypatch, tmp_path):
    """Make sure tests never pick up a real ~/.config or env var."""
    monkeypatch.delenv(telescopes.ENV_VAR, raising=False)
    monkeypatch.setattr(
        telescopes, "DEFAULT_USER_CONFIG", tmp_path / "no_such_telescopes.toml"
    )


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
        '["FOO Bar"]\n'
        'observatory_name = "Foo Obs"\n'
        "px_scale = 0.3\n"
        'binning = ["XBINNING", "YBINNING"]\n'
        "\n"
        '["RCOS ZWO ASI2600MM Pro"]\n'
        'observatory_name = "Overridden"\n'
        "px_scale = 0.999\n"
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
    cfg.write_text('["ENV Scope"]\npx_scale = 0.1\n')
    monkeypatch.setenv(telescopes.ENV_VAR, str(cfg))
    assert "ENV Scope" in get_telescope_parameters()


def test_explicit_path_takes_precedence_over_env(tmp_path, monkeypatch):
    env_cfg = tmp_path / "env.toml"
    env_cfg.write_text('["ENV Scope"]\npx_scale = 0.1\n')
    arg_cfg = tmp_path / "arg.toml"
    arg_cfg.write_text('["ARG Scope"]\npx_scale = 0.2\n')
    monkeypatch.setenv(telescopes.ENV_VAR, str(env_cfg))
    params = get_telescope_parameters(arg_cfg)
    assert "ARG Scope" in params
    assert "ENV Scope" not in params


def test_missing_explicit_path_raises():
    with pytest.raises(FileNotFoundError):
        get_telescope_parameters("definitely_not_here.toml")


def test_missing_env_var_path_raises(monkeypatch, tmp_path):
    monkeypatch.setenv(telescopes.ENV_VAR, str(tmp_path / "missing.toml"))
    with pytest.raises(FileNotFoundError):
        get_telescope_parameters()
