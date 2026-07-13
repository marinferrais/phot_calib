"""Tests for the run configuration (phot_calib.config)."""

import pytest

from phot_calib.config import TEMPLATE, Config


def test_defaults_mirror_historical_flags():
    cfg = Config()
    assert cfg.run.plate_solve is False
    assert cfg.run.video is True
    assert cfg.masters.nmin == 5
    assert cfg.masters.max_master_age == 14.0
    assert cfg.platesolve.solver == "twirl"
    assert cfg.platesolve.nstars == 15
    assert cfg.platesolve.ncatalog == 30
    assert cfg.platesolve.threshold == 20.0
    assert cfg.platesolve.safe_mode is False
    assert cfg.report.fps == 5


def test_template_round_trips_to_defaults(tmp_path):
    # the init-config template must load back to the exact defaults
    path = tmp_path / "pc_calib.toml"
    path.write_text(TEMPLATE, encoding="utf-8")
    assert Config.load(path) == Config()


def test_load_toml_overrides(tmp_path):
    path = tmp_path / "cfg.toml"
    path.write_text(
        "[run]\nplate_solve = true\n"
        "[masters]\nmax_master_age = 30\n"  # TOML int accepted for a float key
        '[platesolve]\nsolver = "astrometry"\nnstars = 40\n'
    )
    cfg = Config.load(path)
    assert cfg.run.plate_solve is True
    assert cfg.masters.max_master_age == 30.0
    assert cfg.platesolve.solver == "astrometry"
    assert cfg.platesolve.nstars == 40
    # untouched keys keep their defaults
    assert cfg.run.video is True
    assert cfg.report.fps == 5


def test_load_unknown_section_raises(tmp_path):
    path = tmp_path / "cfg.toml"
    path.write_text("[nonsense]\nx = 1\n")
    with pytest.raises(ValueError, match=r"unknown config section \[nonsense\]"):
        Config.load(path)


def test_load_unknown_key_raises(tmp_path):
    path = tmp_path / "cfg.toml"
    path.write_text("[run]\nplatesolve = true\n")  # typo of plate_solve
    with pytest.raises(ValueError, match=r"unknown key \[run\] platesolve"):
        Config.load(path)


def test_load_wrong_type_raises(tmp_path):
    path = tmp_path / "cfg.toml"
    path.write_text('[masters]\nnmin = "five"\n')
    with pytest.raises(ValueError, match=r"\[masters\] nmin expects int"):
        Config.load(path)


def test_apply_set_coerces_types():
    cfg = Config()
    cfg.apply_set("run.plate_solve=true")
    cfg.apply_set("masters.nmin=7")
    cfg.apply_set("platesolve.threshold=12.5")
    cfg.apply_set("platesolve.solver=astrometry")
    cfg.apply_set("run.video=false")
    assert cfg.run.plate_solve is True
    assert cfg.masters.nmin == 7
    assert cfg.platesolve.threshold == 12.5
    assert cfg.platesolve.solver == "astrometry"
    assert cfg.run.video is False


@pytest.mark.parametrize(
    "expr, match",
    [
        ("run.plate_solve", "expects section.key=value"),
        ("plate_solve=true", "expects section.key=value"),
        ("nope.key=1", "unknown section 'nope'"),
        ("run.nope=1", r"unknown key \[run\] nope"),
        ("masters.nmin=lots", r"\[masters\] nmin expects int"),
        ("run.video=maybe", r"\[run\] video expects true/false"),
    ],
)
def test_apply_set_rejects_bad_expressions(expr, match):
    with pytest.raises(ValueError, match=match):
        Config().apply_set(expr)


def test_validate_rejects_unknown_solver(tmp_path):
    path = tmp_path / "cfg.toml"
    path.write_text('[platesolve]\nsolver = "sextractor"\n')
    with pytest.raises(ValueError, match="solver must be"):
        Config.load(path)


def test_run_kwargs_maps_to_pipeline_arguments():
    import inspect

    from phot_calib import pc_run

    cfg = Config()
    kwargs = cfg.run_kwargs()
    # empty cache string becomes None (main's default)
    assert kwargs["astrometry_cache"] is None
    cfg.platesolve.astrometry_cache = "/tmp/idx"
    assert cfg.run_kwargs()["astrometry_cache"] == "/tmp/idx"
    # every produced kwarg is a real parameter of pc_run.main
    params = set(inspect.signature(pc_run.main).parameters)
    assert set(kwargs) <= params
