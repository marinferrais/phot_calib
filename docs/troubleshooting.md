# Troubleshooting

Where to look first, always: the night's human log
(`datacalib/<night>/<timestamp>.log`), then `pc status <night_dir>` for the
per-stage summary, then `platesolve.ecsv` for astrometry. Re-run with `-v`
(or `-vv`) for more console detail.

## "Unknown telescope" / registry errors at ingest

The observatory is resolved from the FITS headers against the registry. If
your instrument is not bundled, write an override TOML (see the README —
only the keys you set, deep-merged on top of the built-ins) and point the
pipeline at it with `-t FILE`, `$PHOT_CALIB_TELESCOPES`, or
`~/.config/phot_calib/observatories.toml`. A missing required calibration
key (trim region, pixel scale, …) is reported by name — add just that key
to your override file.

## A night aborts with "foreign file"

Ingest requires a homogeneous night: one telescope, one instrument, one
date. The message names the offending file — usually a stray frame copied
from another instrument, or a test exposure. Move it out of the night folder
and re-run.

## Groups skipped: "missing master"

The night had fewer than `nmin` frames of some calibration type *and* no
reusable master was found in `datacalib/<ABBRV>_mcalibs.ecsv`. Options:

- lower `--set masters.nmin=3` if you accept noisier masters;
- process an earlier night that has calibration frames first, so its masters
  enter the log and can be reused;
- if the instrument genuinely has no such frame type (e.g. no bias on a
  CMOS camera), set `require_masters` for that telescope in your registry
  override — the missing master is then replaced by its neutral value
  instead of skipping the group.

If a reused master triggers an age warning, the data is still processed —
judge from the warning whether you trust a flat that old.

## Plate-solving fails on many frames

Check the `reason` column of `platesolve.ecsv`:

- **few matches** on crowded fields: the default `twirl` backend struggles
  in dense star fields or with saturated bright stars. Install the
  astrometry.net backend (`uv sync --extra astrometry`, Linux/macOS or WSL
  only) and use `--set platesolve.solver=astrometry`.
- **few detections**: raise sensitivity by lowering
  `--set platesolve.threshold=10`, or check the frames — clouds and heavy
  moon can genuinely leave too few stars.
- **high RMS everywhere**: usually a wrong pixel scale in the registry for
  this instrument/binning — verify your override values.
- mixed pointings in a night (surveys, multiple targets on one folder):
  use `--set platesolve.safe_mode=true` so the field is re-derived per frame
  instead of propagated.
- to inspect and decide interactively per suspect frame, run with `-i`
  (a terminal is required).

Re-solving does not require re-calibrating: `pc platesolve <night_dir>`.

## "Night is up to date" but I want it re-run

The manifest says every stage is done under the same settings. `--force`
redoes the whole night; `--from <stage>` redoes from a stage; a single-stage
command (`pc report <night_dir>`) redoes just that stage. Note that changing
any config knob changes the configuration hash, which also invalidates the
freshness check automatically.

## Asteroid names not resolved (`number`/`name` blank)

Target resolution uses rocks' local index and never blocks the pipeline.
Blank columns mean the `OBJECT` header value did not resolve — typos, or a
non-asteroid target. The frames are still calibrated under the sanitised raw
name. To fix the naming, correct `OBJECT` (or rename the output folder) —
the photometry stage resolves targets independently.

## Windows notes

- The **astrometry.net backend does not install on Windows** (it builds a C
  engine) — use WSL for dense-field nights, or stay on `twirl`.
- If a log file appears locked ("in use by another process"), a previous
  run's handle is still open — close stray Python processes; the pipeline
  releases its log handles at the end of each night precisely for this.
- Paths with spaces work, but keep night folder names plain (the target
  part of output names is sanitised automatically).

## The video stage is slow or unwanted

`--no-video` skips it (or `video = false` in `[run]`); `--set report.fps=10`
makes shorter videos. `--from report` re-renders only the video and log.
