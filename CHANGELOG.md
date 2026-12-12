# Changelog

Notable changes, newest first; the [docs/](docs/) pages describe the
pipeline as it is. Releases get a version heading when one is cut.

## Unreleased — scikit-image deprecation notice

- **No more `binary_opening is deprecated` in the middle of the plate-solving
  progress bar.** The notice comes from eloy's star detection with
  scikit-image 0.26; results were never affected. Only that message is
  silenced, around that one call.
- **scikit-image is capped below 0.28**, the release that removes the
  function: eloy 0.0.11b0 (the latest) imports it, so phot_calib would stop
  starting. Lift the cap once eloy has moved off it. `opening`, the suggested
  replacement, is not a drop-in here: with the even 2x2 kernel used for
  plate-solving it gives a different mask.

## 2026-12-11 — photsuite-core 0.2.0

- **photsuite-core 0.2.0.** The git dependency is pinned to `v0.2.0` (site
  coordinates in the observatory registry), the tag mophot and
  phot_lightcurves use: pip refuses two different tags of the same git
  dependency in one environment ("conflicting URLs for package
  `photsuite-core`"), so phot_calib could not be pip-installed next to them.
  Installed as separate uv tools they were never affected.

## 2026-07-16 — suite review batches A–E

- **Step split completed.** Every stage is a
  `run_<stage>(ctx, rec)` function over `steps/base.py`'s
  `Context`/`Options`; `pc_run.main` is a ~150-line chain. New per-stage
  subcommands `pc ingest|trim|masters|calibrate|platesolve|report <night>`
  (a single-stage run updates only its own manifest record). `pc_run` is
  a thin alias of `pc run` (legacy flags translated to `--set`; it now
  also reads a `pc_calib.toml` next to the target). `pc trim` /
  `pc platesolve` now mean the per-night stages; the per-file tools keep
  their `pc_trim` / `pc_platesolve` aliases. The historical re-export
  shims in `pc_run` and `fits_platesolve` are gone.
- **photsuite-core adoption.** The observatory registry data + merge
  mechanics, rocks naming (now asyncio-guarded here too) and the logging
  building blocks come from the shared core; the bundled
  `observatories.toml` copy is deleted and the suite-wide override hook
  (`$PHOTSUITE_OBSERVATORIES` / `~/.config/photsuite/`) joins the
  precedence chain. `obsparam()` reports missing calibration constants
  with a clear message.
- **Manifest converged on the mophot JSON shape**: top-level `steps`
  (was `stages`), records carry `status/started/finished/duration_s/
  config_hash/metrics/warnings` (+ `error` on failure, previously not
  recorded). Legacy `stages` manifests migrate transparently on load.
- **Conventions**: Python floor ≥ 3.11 (was 3.12), ruff at 100 columns,
  version single-sourced in `__init__.py` (hatch dynamic version), CI
  matrix {ubuntu, windows} × {3.11, 3.12}, LICENSE (MIT) added.
- **Fixes**: `fits_log` resolves via INSTRUME when TELESCOP is absent
  (was stricter than the registry); the empty-directory case is a
  dedicated `NoFramesError`, and the report stage only swallows that
  (a mixed-telescope inconsistency now fails the stage); the master log
  widens string columns instead of silently truncating at legacy fixed
  widths; the dark build→reuse fallback without a bias is warned about;
  stale uv-script shebangs removed.
- mophot now reads the plate-solve provenance stamped in the calibrated
  headers (PLTSOLVD/WCSRMS/WCSNMTCH) — the suite hand-off, landed on the
  mophot side.

Earlier history: the 2026-07-12/13 restructure is recorded in the git log.
