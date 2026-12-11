# phot_calib

Calibration of astronomical images pipeline

----

Pipeline to automatically calibrate astronomical images.
Rely on [eloy](https://github.com/lgrcia/eloy) for the calibration part.

## Documentation

This README covers installation and everyday usage. The full documentation
lives in [docs/](docs/):

- [docs/guide.md](docs/guide.md) — the six stages, running and resuming, the
  full configuration reference, and troubleshooting;
- [docs/outputs.md](docs/outputs.md) — every file the pipeline writes
  (tables, manifest, header keywords) and how to interpret it;
- [docs/methods.md](docs/methods.md) — how masters, calibration and
  plate-solving actually work.

## Installation

Requires Python ≥ 3.11. The recommended way is [uv](https://docs.astral.sh/uv/):
it installs phot_calib with its optional extra as an isolated tool, in an
environment of its own, so it cannot change the packages of an existing Python
install (Anaconda, a project venv), and puts the `pc` command (plus the `pc_*`
per-file tools) on your PATH.

```bash
# once, if uv is missing (Windows: https://docs.astral.sh/uv/getting-started/installation/);
# then open a new shell
curl -LsSf https://astral.sh/uv/install.sh | sh

uv tool install --no-sources "phot-calib[astrometry] @ git+https://github.com/marinferrais/phot_calib.git"
pc --version
```

`--no-sources` tells uv to ignore the repo's dev-only `[tool.uv.sources]`
override and pull the shared suite core (`photsuite-core`) from GitHub. The
`astrometry` extra is the astrometry.net plate-solving backend (see
[Plate-solving backends](#plate-solving-backends)); it only builds on Linux and
macOS, so on Windows install `"phot-calib @ git+https://github.com/marinferrais/phot_calib.git"`
without it.

### Updating

```bash
uv tool upgrade phot-calib   # or: uv tool upgrade --all
```

uv remembers the URL, the extra and `--no-sources`: it fetches the latest
`main` and updates the dependencies with it (photsuite-core included), or
prints "Nothing to upgrade". To stay on a release, install from its tag
(`...phot_calib.git@v0.2.0`): `uv tool upgrade` then keeps that tag, and running
`uv tool install` again with another tag switches to it. `uv tool list` shows
what is installed.

### With pip

To use phot_calib inside an existing environment instead:

```bash
pip install "phot-calib[astrometry] @ git+https://github.com/marinferrais/phot_calib.git"
```

pip upgrades what phot_calib needs in that environment (numpy 2, astropy 7.2,
…), which can affect the other packages there, Anaconda's in particular. Install
phot_calib one way only: a pip copy in Anaconda's `bin`, usually first in PATH,
hides the uv tool (`which -a pc` lists both).

### Development

Clone the repo and sync. `uv sync` resolves `photsuite-core` from
`../photsuite_core` as an editable checkout, so clone it alongside; or use
`pip install -e .` to pull the shared core from GitHub instead.

```bash
git clone https://github.com/marinferrais/phot_calib.git
cd phot_calib
uv sync
uv run pytest
```

## Usage

0. Add your telescope settings if needed.

A handful of telescopes are built into the suite's shared registry
(`photsuite_core`'s bundled `observatories.toml` — one file serves
phot_calib, mophot and phot_lightcurves). To add your own — or change a
single value of a built-in one — create an override TOML with just the keys you
set (it is deep-merged on top of the bundled registry); see
[setup/observatories.example.toml](setup/observatories.example.toml) for the
format. Point the pipeline at it, in this order of precedence:

```bash
pc_run --telescopes /path/to/observatories.toml listraw.txt  # explicit
export PHOT_CALIB_TELESCOPES=/path/to/observatories.toml     # environment variable
# or place it at the default location:
#   ~/.config/phot_calib/observatories.toml
```

Because your telescopes live in your own file (not in the tracked source), they
are never lost or conflicted on `git pull`.

The registry schema is the same as [mophot](https://github.com/marinferrais/mophot)'s,
so **one file can configure both pipelines**. If you already keep a mophot
observatory config, phot_calib picks it up automatically as a fallback —
`$MOPHOT_OBSERVATORIES`, then `~/.config/mophot/observatories.toml` — after its
own settings. Full precedence: `--telescopes` > `$PHOT_CALIB_TELESCOPES` >
`$MOPHOT_OBSERVATORIES` > `~/.config/phot_calib/observatories.toml` >
`~/.config/mophot/observatories.toml`.

1. Structure you raw data. Here is an example for a telescope named myobservatory (MO):
```text
myobservatory/
├── dataraw
│   ├── 2026-03-04
│   ├── 2026-03-06
│   ├── 2026-03-07
│   ├── 2026-03-09
│   ├── listraw.txt
└── datacalib
```

2. Choose the nights to process by adding the corresponding folder name to listraw.txt. It contains the dates to process (lines starting with # are ignored):

```text
2026-03-04
2026-03-06
2026-03-07
#2026-03-09
```

3. Run the pipeline with the `pc` command installed by the package:
```bash
pc run listraw.txt
```

From a development clone (see [Development](#development)), run it through uv
instead (change <path_to> to where phot_calib is cloned):
```bash
uv run --project <path_to>/phot_calib pc run listraw.txt
```

If one night fails, the error is logged and the remaining nights are still
processed; a summary of failed nights is printed at the end (and the command
exits non-zero).

The `pc` command (grammar shared with mophot) also runs single stages and
reads an optional per-run TOML config:
```text
pc run listraw.txt          all listed nights
pc run <night_dir>          a single night, no list file needed
pc ingest|trim|masters|calibrate|platesolve|report <night_dir>
                            run one stage (ingest/trim re-run first where
                            needed; earlier products are reused from disk)
pc status <night_dir>       manifest summary
pc init-config              write a template pc_calib.toml
pc log <dir>                the standalone FITS-log tool
```
The historical `pc_run` command remains as a thin alias of `pc run` — its
legacy flags are translated to `--set` overrides, and like `pc run` it now
also picks up a `pc_calib.toml` sitting next to the target.
`pc run` reads a `pc_calib.toml` sitting next to the list file / night
directory (or an explicit `-c FILE`), and any key can be overridden on the
command line with `--set section.key=value` (repeatable), e.g.:
```bash
pc run --set platesolve.solver=astrometry --set masters.nmin=7 listraw.txt
```

Every run writes a machine-readable `manifest.json` into `datacalib/<night>`
(per-stage status, duration, metrics and warnings) next to a per-frame night
table `<ABBRV>_<date>.ecsv` (raw `filename`, `file_trimmed`, `file_calib` for
every frame) and, when plate-solving ran, a `platesolve.ecsv` QC table (per
frame: solved, method, RMS, matched stars, reason). `pc status <night_dir>`
pretty-prints the manifest. On a re-run, a night whose manifest is complete
under the same settings is skipped; `--force` redoes it, and
`--from masters|calibrate|platesolve|report` restarts at a stage, reusing the
earlier products from disk:
```bash
pc run listraw.txt                      # second invocation: skips fresh nights
pc run --force listraw.txt              # redo everything
pc run --from report <night_dir>        # only rebuild the log/video
pc status <night_dir>                   # what happened, per stage
```

The standalone per-file tools are installed alongside the pipeline (all
accept `--help`; note `pc trim`/`pc platesolve` are the per-*night* stage
subcommands above, while these operate on explicit files):
```text
pc_log <dir>              Write the FITS log of a directory
pc_trim -t <trim> <files> Trim the overscan sections of FITS images
pc_platesolve <files>     Plate-solve FITS images
```

The calibrated data are put in a sibling `datacalib/<night>` directory. Within
each night, the calibrated science frames are grouped into one subfolder per
target and filter, named `<target>_<abbrv>_<date>_<filter>`; the master
calibration frames stay in the night root:
```text
myobservatory/
├── dataraw
│   ├── 2026-03-04
│   ├── 2026-03-06
│   ├── 2026-03-07
│   ├── 2026-03-09
│   ├── listraw.txt
│   └── MO_2026.ecsv
└── datacalib
    ├── 2026-03-04
    │   ├── 466_MO_2026-03-04_R/     # calibrated frames, one folder
    │   ├── 3063_MO_2026-03-04_R/    #   per target and filter
    │   ├── mbias_B2.fits            # masters stay in the night root
    │   ├── mdark_B2.fits
    │   └── mflat_R_B2.fits
    ├── 2026-03-06
    ├── 2026-03-07
    ├── MO_2026.ecsv
    └── MO_mcalibs.ecsv
```
The target part of the folder name follows the observed object, resolved via
[rocks](https://github.com/maxmahlke/rocks): numbered minor planets use their
number (`00466` → `466`), unnumbered ones their provisional designation without
the space (`1997 NC1` → `1997NC1`), and comets their designation (`0010P` →
`10P`). Unresolved targets (e.g. GRBs) keep their raw `OBJECT` value.

dataraw/MO_2026.ecsv are logs of the raw data, datacalib/MO_2026.ecsv the logs of the calibrated data for that year, and datacalib/MO_mcalibs.ecsv the logs of the master calibration frames. These machine-read logs use the plain-text [ECSV](https://docs.astropy.org/en/stable/io/ascii/ecsv.html) format so column types survive re-reading; legacy `.log` versions from older pipeline runs are picked up and migrated automatically. Alongside the raw `object` column, the logs carry rocks-resolved `number` and `name` columns for science frames (blank for calibration frames and unresolved targets). Each night also has its own human-readable log file and a .mp4 video of the calibrated images.

The raw data in `dataraw` is never modified. If the telescope defines an overscan
trim, the overscan-trimmed copies are written to a sibling `datatrim/<night>`
directory and the pipeline reads those; you can delete `datatrim` after a run to
reclaim space.

Options:
```text
  -d, --display       Display calibration master frames
  -ps, --plate_solve  Enable plate-solving of calibrated images
  -sm, --safe_mode    Recompute the pixel scale, image center and update gaia catalog for each images during plate-solving (safer but slower)
  -n, --nstars        Number of catalog stars to use for plate-solving (default: 15)
  --ncatalog          Brightest catalog stars used for the twirl blind solve (default: 30)
  --threshold         Star-detection threshold used during plate-solving (default: 20)
  --solver            Plate-solving backend: twirl (default) or astrometry (see below)
  --astrometry-cache  Directory for astrometry.net index files
  -i, --interactive   Prompt to inspect/skip frames with an unreliable WCS during plate-solving (default: skip them automatically)
  -t, --telescopes    Path to a user telescope TOML config (see "Add your telescope settings" above)
  --nmin              Minimum number of frames required to build a master (default: 5)
  --max-master-age    Warn when a reused master is older than this many days (default: 14)
  --no-video          Skip making the MP4 of the calibrated images
  --fps               Frames per second of the calibrated-images video (default: 5)
```

### Plate-solving backends

When a frame already carries an approximate WCS from the acquisition software
(as most telescope control programs write), plate-solving starts from it and
refines it against Gaia directly — no blind solve needed, which also rescues
crowded fields. The backends below are only used for frames without a usable
prior.

The default `twirl` backend needs no extra dependencies and is excellent on
sparse fields, but it can fail on dense or heavily-saturated fields (crowded
star fields, bright-moon nights). For those, an optional **astrometry.net**
backend is far more robust — it is constrained by the known pixel scale and
header pointing, and handles saturated bright stars gracefully.

It relies on the [`astrometry`](https://pypi.org/project/astrometry/) package,
which builds a C engine and therefore **only installs on Linux and macOS** (not
Windows — use WSL there). Install the extra and select it:

```bash
uv sync --extra astrometry
pc_run -ps --solver astrometry listraw.txt
```

On first use it downloads the astrometry.net index files matching your field
size into `~/.cache/phot_calib/astrometry` (override with `--astrometry-cache`).
Because a night's frames share one pointing, the pipeline blind-solves the first
frame and propagates that solution to the rest, so astrometry.net is only
invoked a handful of times per night.