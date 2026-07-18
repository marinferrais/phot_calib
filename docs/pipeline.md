# The calibration pipeline, stage by stage

`phot_calib` turns a night of raw FITS frames into bias/dark/flat-calibrated,
optionally plate-solved images that a photometry pipeline (such as
[mophot](https://github.com/marinferrais/mophot)) can ingest directly. Every
action is logged, every product is recorded on disk, and the raw data is never
modified.

See the [README](../README.md) for installation and a quick start,
[outputs.md](outputs.md) for every file the pipeline writes and how to read it,
[methods.md](methods.md) for how the calibration and plate-solving actually
work, and [troubleshooting.md](troubleshooting.md) when something goes wrong.

## The six stages

```
raw FITS (dataraw/<night>)                    [immutable]
    │
[1 ingest]      scan headers → night table; resolve the observatory
    │           and the targets; update the cumulative year log
    │
[2 trim]        overscan-trimmed copies → datatrim/<night>
    │           (only for telescopes that define a trim region)
    │
[3 masters]     master bias/dark/flat per binning (and readout mode,
    │           filter); reuse from previous nights when too few frames
    │
[4 calibrate]   calibrate each target/filter group with its masters
    │           → datacalib/<night>/<target>_<abbrv>_<date>_<filter>/
    │
[5 platesolve]  (optional) write a validated WCS into the calibrated
    │           frames, with per-frame quality control
    │
[6 report]      calibrated-data log, night video (MP4), final manifest
```

**ingest** discovers the FITS files (case-insensitive suffixes, one subfolder
level), resolves the observatory from the headers via the registry, and checks
that the night is homogeneous — one telescope, one instrument, one date. A
foreign file aborts the night with a message naming the file. It then builds
the night table (one row per frame: time, type, binning, filter, pointing,
target, …), resolves asteroid targets to their number and name, and folds the
night into the cumulative per-year log.

**trim** applies the telescope's overscan trim region (from the registry) to
all frames, writing the trimmed copies to a sibling `datatrim/<night>`
directory. The raw files are untouched; `CRPIX1/2` are shifted so any existing
WCS stays valid. Telescopes without a trim region skip this stage.

**masters** builds a master bias, dark and flat per binning (and readout mode;
flats also per filter) when at least `nmin` frames of that kind exist.
Otherwise it reuses the nearest-in-time master from previous nights, recorded
in the cumulative master log, and warns when the reused master is older than
`max_master_age` days. See [methods.md](methods.md#master-frames) for the
exact policy.

**calibrate** processes the science frames per (target, filter, binning)
group: it selects the three masters, applies them (the arithmetic is delegated
to [eloy](https://github.com/lgrcia/eloy)), and writes float32 frames with
provenance keywords into one folder per group. A group whose required masters
are missing is skipped with a recorded reason — never silently.

**platesolve** (enabled with `-ps` or `run.plate_solve = true`) writes a
validated WCS into each calibrated science frame: refining an existing
approximate WCS when the acquisition software wrote one, blind-solving
otherwise, and gating every solution on match fraction and RMS. Per-frame
results go to `platesolve.ecsv`. See
[methods.md](methods.md#plate-solving) for the solve ladder.

**report** writes the calibrated-data log (folded into the calibrated year
log), renders an MP4 of the night's calibrated frames, and finalises the
manifest.

## Running the pipeline

```
pc run listraw.txt            all stages for each listed night
pc run <night_dir>            a single night, no list file needed
pc ingest|trim|masters|calibrate|platesolve|report <night_dir>
                              run one stage on its own
pc status <night_dir>         pretty-print the night manifest
pc init-config                write a template pc_calib.toml
pc log <dir>                  the standalone FITS-log tool
```

`listraw.txt` lives in `dataraw/` and lists the night folders to process, one
per line (`#` comments a line out). Nights are processed independently: if one
fails, the error is logged, the remaining nights still run, a summary of
failed nights is printed at the end, and the command exits non-zero.

The historical commands remain as thin aliases: `pc_run` (its legacy flags
map onto the config keys below), `pc_log`, and the per-file tools `pc_trim`
and `pc_platesolve` (note that `pc trim` / `pc platesolve` — with a space —
are the per-night stages above, while the underscore versions operate on
explicit files).

### Re-running and resuming

Every run records what it did in `datacalib/<night>/manifest.json`. On a
re-run:

- a night whose manifest is complete **under the same configuration** is
  skipped (the settings are hashed, so changing any knob triggers a re-run);
- `--force` redoes the night regardless;
- `--from masters|calibrate|platesolve|report` restarts at a stage, reusing
  the earlier products from disk (ingest and trim are cheap and always re-run
  first where needed);
- a single-stage command (`pc calibrate <night>`) runs just that stage and
  updates only its own manifest record.

```bash
pc run listraw.txt                  # second invocation: skips fresh nights
pc run --force listraw.txt          # redo everything
pc run --from report <night_dir>    # only rebuild the log/video
pc platesolve <night_dir>           # (re-)solve an already-calibrated night
```

## Configuration

Three layers, most specific wins.

**1. The observatory registry** holds everything per-instrument: header
keyword mapping, trim regions, pixel scale, gain, saturation level, the
abbreviation used in file names, and per-telescope stage defaults such as
`require_masters`. A handful of telescopes are bundled; to add your own or
override a single value, write a TOML with just the keys you set — it is
deep-merged on top of the bundled registry. See the README section
"Add your telescope settings" for the file format and the lookup precedence.

**2. The run config** — an optional `pc_calib.toml` next to the list file or
night directory (or given explicitly with `-c FILE`). Every key is optional
and defaulted; `pc init-config` writes this template:

```toml
[run]
plate_solve = false     # solve WCS of the calibrated frames (-ps)
video = true            # MP4 of the calibrated night (--no-video to disable)

[masters]
nmin = 5                # min frames to build a master; fewer -> reuse nearest
max_master_age = 14.0   # warn when a reused master is older than this (days)

[platesolve]
solver = "twirl"        # twirl | astrometry (needs the astrometry extra)
nstars = 15             # detected sources used for matching
ncatalog = 30           # brightest catalog stars for the twirl blind solve
threshold = 20.0        # initial detection threshold (lowered adaptively)
safe_mode = false       # re-derive the field per frame; disables propagation
astrometry_cache = ""   # index-file dir ("" = ~/.cache/phot_calib/astrometry)

[report]
fps = 5                 # frames per second of the night video
```

**3. The command line** — the common toggles are flags (`-ps`, `--no-video`,
`-v/-vv`, `-d/--display`, `-i/--interactive`, `-t/--telescopes FILE`), and
*any* config key can be overridden with `--set section.key=value`
(repeatable):

```bash
pc run --set platesolve.solver=astrometry --set masters.nmin=7 listraw.txt
```

The resolved configuration is hashed into the manifest, which is what makes
the skip-if-fresh logic safe.

## What fails, and how

- **Structural problems fail loud and early**: an unknown telescope, a mixed
  night, a malformed override TOML, a missing `dataraw` layout. The night is
  reported failed; other nights in the batch still run.
- **Per-frame or per-group problems degrade with a recorded reason**: missing
  header metadata falls back to defaults; a group with missing required
  masters is skipped and the reason lands in the manifest; a frame that will
  not solve keeps flowing without a WCS and gets a `reason` in
  `platesolve.ecsv`.
- **Exit code**: non-zero when any night failed, so automation notices.
- `--interactive` prompts are opt-in and refused when stdin is not a
  terminal, so unattended runs never hang.
