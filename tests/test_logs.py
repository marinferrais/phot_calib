"""Tests for the logging setup (phot_calib.logs)."""

import logging

from phot_calib import logs


def _owned(handlers):
    return [h for h in handlers if getattr(h, logs._OWNED, False)]


def test_setup_writes_timestamped_file_and_teardown_cleans_up(tmp_path):
    log = logs.setup(tmp_path, verbosity=1)
    try:
        log.info("hello world")
        # a timestamped .log file was created and received the record
        files = list(tmp_path.glob("*.log"))
        assert len(files) == 1
        assert "hello world" in files[0].read_text(encoding="utf-8")
    finally:
        logs.teardown()
    # teardown detached every handler we own (the NullHandler stays)
    assert _owned(logging.getLogger("phot_calib").handlers) == []


def test_setup_is_idempotent_across_nights(tmp_path):
    # a batch calls setup once per night; handlers must not accumulate
    logs.setup(tmp_path / "n1", verbosity=1)
    logs.setup(tmp_path / "n2", verbosity=1)
    owned = _owned(logging.getLogger("phot_calib").handlers)
    # exactly one file + one console handler, not two nights' worth
    assert len(owned) == 2
    logs.teardown()


def test_console_verbosity_controls_level(tmp_path):
    logs.setup(tmp_path, verbosity=0)  # warnings only
    console = [
        h
        for h in _owned(logging.getLogger("phot_calib").handlers)
        if isinstance(h, logs.TqdmHandler)
    ]
    assert console and console[0].level == logging.WARNING
    logs.teardown()


def test_capture_warnings_collects_warning_records(tmp_path):
    logs.setup(tmp_path, verbosity=1)
    try:
        with logs.capture_warnings() as captured:
            logs.logger.info("not captured")
            logs.logger.warning("captured problem")
        assert captured == ["captured problem"]
    finally:
        logs.teardown()


def test_quiet_dependency_warnings_filters_fitsfixedwarning():
    import warnings

    from astropy.wcs import FITSFixedWarning

    logs.quiet_dependency_warnings()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        logs.quiet_dependency_warnings()  # re-assert inside the recording block
        warnings.warn("fixup", FITSFixedWarning)
    assert not any(isinstance(w.message, FITSFixedWarning) for w in caught)
