"""Tests for the unified ``pc`` command (phot_calib.cli)."""

import pytest

from phot_calib import cli, pc_run
from phot_calib.config import TEMPLATE


@pytest.fixture()
def capture_run(monkeypatch):
    """Intercept pc_run.run_nights and record how the CLI called it."""
    calls = []

    def fake_run_nights(nights, **kwargs):
        calls.append((list(nights), kwargs))
        return []  # no failed nights

    monkeypatch.setattr(pc_run, "run_nights", fake_run_nights)
    return calls


def test_run_single_night_directory(tmp_path, capture_run):
    night = tmp_path / "dataraw" / "20260304"
    night.mkdir(parents=True)

    assert cli.main(["run", str(night)]) == 0

    nights, kwargs = capture_run[0]
    assert nights == [night]
    # defaults flow through
    assert kwargs["plate_solve"] is False
    assert kwargs["video"] is True
    assert kwargs["nmin"] == 5
    assert kwargs["ncatalog"] == 30
    assert kwargs["verbosity"] == 1


def test_run_listraw_file(tmp_path, capture_run):
    (tmp_path / "20260304").mkdir()
    (tmp_path / "20260306").mkdir()
    listraw = tmp_path / "listraw.txt"
    listraw.write_text("20260304\n# a comment\n\n20260306\n")

    assert cli.main(["run", str(listraw)]) == 0

    nights, _ = capture_run[0]
    assert [n.name for n in nights] == ["20260304", "20260306"]


def test_run_flags_and_set_overrides(tmp_path, capture_run):
    night = tmp_path / "n"
    night.mkdir()

    code = cli.main(
        [
            "run",
            "-ps",
            "--no-video",
            "--set",
            "platesolve.solver=astrometry",
            "--set",
            "masters.nmin=9",
            "-v",
            str(night),
        ]
    )

    assert code == 0
    _, kwargs = capture_run[0]
    assert kwargs["plate_solve"] is True
    assert kwargs["video"] is False
    assert kwargs["solver"] == "astrometry"
    assert kwargs["nmin"] == 9
    assert kwargs["verbosity"] == 2


def test_run_discovers_config_next_to_target(tmp_path, capture_run):
    night = tmp_path / "n"
    night.mkdir()
    (night / "pc_calib.toml").write_text("[run]\nplate_solve = true\n[report]\nfps = 9\n")

    assert cli.main(["run", str(night)]) == 0

    _, kwargs = capture_run[0]
    assert kwargs["plate_solve"] is True
    assert kwargs["fps"] == 9


def test_run_bad_set_exits_2(tmp_path, capture_run, capsys):
    night = tmp_path / "n"
    night.mkdir()
    assert cli.main(["run", "--set", "run.nope=1", str(night)]) == 2
    assert "unknown key" in capsys.readouterr().err
    assert capture_run == []  # nothing ran


def test_run_missing_target_exits_2(tmp_path, capture_run, capsys):
    assert cli.main(["run", str(tmp_path / "missing")]) == 2
    assert "no such file or directory" in capsys.readouterr().err


def test_run_reports_failed_nights_in_exit_code(tmp_path, monkeypatch):
    night = tmp_path / "n"
    night.mkdir()
    monkeypatch.setattr(pc_run, "run_nights", lambda nights, **kw: ["n"])
    assert cli.main(["run", str(night)]) == 1


def test_init_config_writes_template_and_refuses_overwrite(tmp_path, capsys, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert cli.main(["init-config"]) == 0
    written = tmp_path / "pc_calib.toml"
    assert written.read_text(encoding="utf-8") == TEMPLATE
    # a second call must not clobber the user's edited file
    assert cli.main(["init-config"]) == 2
    assert "refusing to overwrite" in capsys.readouterr().err


def test_run_passes_force_and_from_stage(tmp_path, capture_run):
    night = tmp_path / "n"
    night.mkdir()

    assert cli.main(["run", "--force", "--from", "calibrate", str(night)]) == 0

    _, kwargs = capture_run[0]
    assert kwargs["force"] is True
    assert kwargs["from_stage"] == "calibrate"


def test_status_without_manifest_exits_2(tmp_path, capsys):
    night = tmp_path / "n"
    night.mkdir()
    assert cli.main(["status", str(night)]) == 2
    assert "no manifest" in capsys.readouterr().err


def test_delegates_to_standalone_tools(monkeypatch):
    from phot_calib import fits_log

    seen = []
    monkeypatch.setattr(fits_log, "cli", lambda argv=None: seen.append(argv) or 0)
    assert cli.main(["log", "somedir"]) == 0
    assert seen == [["somedir"]]


def test_stage_subcommand_runs_single_stage(tmp_path, capture_run):
    night = tmp_path / "n"
    night.mkdir()

    assert cli.main(["masters", str(night)]) == 0

    _, kwargs = capture_run[0]
    assert kwargs["only_stage"] == "masters"
    assert kwargs["from_stage"] is None
    assert kwargs["force"] is False


def test_run_passes_no_only_stage(tmp_path, capture_run):
    night = tmp_path / "n"
    night.mkdir()
    assert cli.main(["run", str(night)]) == 0
    _, kwargs = capture_run[0]
    assert kwargs["only_stage"] is None


def test_pc_run_alias_translates_legacy_flags(tmp_path, capture_run):
    """The historical pc_run command is a thin alias of `pc run`: its legacy
    flags become --set overrides of the unified CLI."""
    night = tmp_path / "n"
    night.mkdir()

    code = pc_run.cli(["-ps", "--nmin", "7", "-sm", "--fps", "9", "--no-video", str(night)])

    assert code == 0
    _, kwargs = capture_run[0]
    assert kwargs["plate_solve"] is True
    assert kwargs["nmin"] == 7
    assert kwargs["safe_mode"] is True
    assert kwargs["fps"] == 9
    assert kwargs["video"] is False
