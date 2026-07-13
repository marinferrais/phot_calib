"""Tests for the night manifest (phot_calib.manifest)."""

import json

import pytest

from phot_calib import logs
from phot_calib.manifest import Manifest, run_hash


def test_stage_records_status_duration_and_roundtrip(tmp_path):
    path = tmp_path / "manifest.json"
    m = Manifest(path, night="20260304", observatory="SY", config_hash="abc123")
    with m.stage("ingest") as rec:
        rec["metrics"] = {"n_files": 21}

    again = Manifest.load(path)
    stage = again.data["stages"]["ingest"]
    assert stage["status"] == "done"
    assert stage["metrics"] == {"n_files": 21}
    assert stage["duration_s"] >= 0
    assert again.data["night"] == "20260304"
    assert again.data["updated"]


def test_stage_failure_marks_failed_and_still_saves(tmp_path):
    path = tmp_path / "manifest.json"
    m = Manifest(path)
    with pytest.raises(RuntimeError):
        with m.stage("calibrate"):
            raise RuntimeError("boom")
    saved = json.loads(path.read_text(encoding="utf-8"))
    assert saved["stages"]["calibrate"]["status"] == "failed"


def test_stage_captures_warnings(tmp_path):
    m = Manifest(tmp_path / "manifest.json")
    with m.stage("masters"):
        logs.logger.warning("master FLAT is stale")
    assert m.data["stages"]["masters"]["warnings"] == ["master FLAT is stale"]


def test_is_fresh_requires_same_hash_and_done_stages(tmp_path):
    path = tmp_path / "manifest.json"
    m = Manifest(path, config_hash="abc123")
    with m.stage("ingest"):
        pass
    with m.stage("report"):
        pass

    loaded = Manifest.load(path)
    assert loaded.is_fresh("abc123", ["ingest", "report"])
    assert not loaded.is_fresh("otherhash", ["ingest", "report"])  # knobs changed
    assert not loaded.is_fresh("abc123", ["ingest", "platesolve"])  # stage missing
    loaded.mark_skipped("ingest", "--from report")
    assert not loaded.is_fresh("abc123", ["ingest", "report"])  # skipped != done


def test_load_missing_or_corrupt_yields_empty(tmp_path):
    assert Manifest.load(tmp_path / "nope.json").data["stages"] == {}
    bad = tmp_path / "bad.json"
    bad.write_text("{not json", encoding="utf-8")
    assert Manifest.load(bad).data["stages"] == {}


def test_summary_lines_show_stages_and_warnings(tmp_path):
    m = Manifest(tmp_path / "manifest.json", night="20260304", observatory="SY")
    with m.stage("calibrate") as rec:
        rec["metrics"] = {"n_frames": 3}
        logs.logger.warning("something odd")
    m.mark_skipped("platesolve", "--from report")

    text = "\n".join(m.summary_lines())
    assert "night 20260304 (SY)" in text
    assert "calibrate" in text and "done" in text and "n_frames=3" in text
    assert "platesolve" in text and "skipped" in text and "--from report" in text
    assert "something odd" in text


def test_run_hash_is_stable_and_order_independent():
    a = run_hash({"x": 1, "y": "twirl"})
    b = run_hash({"y": "twirl", "x": 1})
    assert a == b
    assert a != run_hash({"x": 2, "y": "twirl"})
