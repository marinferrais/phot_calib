# Outputs and how to read them

Everything the pipeline produces lands next to the raw data, in sibling
directories of `dataraw/`. Nothing is ever written into `dataraw/` itself.

```
myobservatory/
├── dataraw/                    # your raw frames — never modified
│   ├── 20260304/
│   ├── listraw.txt             # nights to process (# comments)
│   └── MO_2026.ecsv            # cumulative raw year log
├── datatrim/                   # overscan-trimmed copies — disposable,
│   └── 20260304/               #   delete after a run to reclaim space
└── datacalib/
    ├── MO_2026.ecsv            # cumulative calibrated year log
    ├── MO_mcalibs.ecsv         # master-frame log (paths relative to here)
    └── 20260304/
        ├── manifest.json       # machine-readable night record
        ├── MO_20260304.ecsv    # per-frame night table
        ├── platesolve.ecsv     # per-frame solve QC (when -ps ran)
        ├── <timestamp>.log     # human run log(s)
        ├── MO_20260304.mp4     # night video
        ├── mbias_B2.fits  mdark_B2.fits  mflat_R_B2.fits
        └── 466_MO_20260304_R/  # calibrated frames, one folder per
                                #   target and filter
```

(`MO` stands for the observatory abbreviation from the registry.)

All machine-read tables use the plain-text
[ECSV](https://docs.astropy.org/en/stable/io/ascii/ecsv.html) format, so
column types survive re-reading; legacy `.log` tables from older pipeline
versions are picked up and migrated automatically.

## The night table — one row per frame

`datacalib/<night>/<ABBRV>_<night>.ecsv` (and the cumulative year logs
`<ABBRV>_<year>.ecsv`) carry, per frame:

| column | meaning |
|---|---|
| `filename` | the raw file |
| `date_obs`, `jd_obs` | observation time (ISO string, Julian date) |
| `object` | the raw `OBJECT` header value |
| `number`, `name` | rocks-resolved asteroid number and name (science frames; blank when unresolved) |
| `type` | frame type: `LIGHT`, `BIAS`, `DARK`, `FLAT` |
| `bin`, `naxis1`, `naxis2` | binning and image size |
| `exptime`, `filter`, `ra`, `dec`, `airmass`, `ccd_temp`, `pierside` | as observed |
| `WCS` | whether the raw header carried a WCS |
| `readoutm` | readout mode (instruments that report one) |
| `file_trimmed` | added by the trim stage: the trimmed copy this frame maps to |
| `file_calib` | added by the calibrate stage: the calibrated output — **empty means the frame was skipped**; the manifest records why |

Following one frame across the night is exactly reading its row:
`filename → file_trimmed → file_calib`. Paths in the night table are stored
relative to the observatory root, so the whole tree can move between machines.

## The master log

`datacalib/<ABBRV>_mcalibs.ecsv` records every master ever built for the
observatory: `filename` (relative to `datacalib/`), `date_obs`, `jd_obs`,
`bin`, `type`, `filter`, `ccd_temp`, `naxis1`, `naxis2` (and `readoutm` where
applicable). It is unique on `(filename, jd_obs)` and sorted by time. This
log is what allows a night with too few calibration frames to reuse the
nearest-in-time master from an earlier night — do not delete it.

Master files themselves are FITS in the night root where they were built:
`mbias_<bin>.fits`, `mdark_<bin>.fits` (in ADU/s), `mflat_<filter>_<bin>.fits`
(normalised).

## The plate-solve QC table

When plate-solving ran, `datacalib/<night>/platesolve.ecsv` has one row per
attempted frame:

| column | meaning |
|---|---|
| `file` | the calibrated frame |
| `solved` | whether a validated WCS was written |
| `method` | `refined` (started from an existing/propagated WCS) or `blind` |
| `solver` | backend used for blind solves: `twirl` or `astrometry` |
| `rms_arcsec` | RMS of matched stars against Gaia, in arcsec |
| `n_matches`, `n_detected` | stars matched vs stars detected |
| `reason` | why the frame was **not** solved (empty on success) |

Reading it: a healthy night has nearly all rows `solved = True` with
`method = refined`, sub-arcsecond `rms_arcsec`, and `n_matches` a large
fraction of `n_detected`. A cluster of `blind` rows means the acquisition
WCS was absent or unusable; rows with a `reason` (too few matches, high RMS)
are the frames to inspect by eye. Frames that did not solve are still
calibrated — they simply carry no WCS, and a downstream photometry pipeline
will flag them at ingest.

## The manifest

`datacalib/<night>/manifest.json` is the machine-readable record of what
happened, the twin of the human log. `pc status <night_dir>` pretty-prints
it. Top level: the pipeline version, the night, the observatory, the
configuration hash of the run, and one record per stage under `steps`:

```json
{
  "pipeline": "phot_calib 0.2.0",
  "night": "20260304",
  "observatory": "MO",
  "config_hash": "a1b2c3",
  "steps": {
    "calibrate": {
      "status": "done",
      "started": "2026-03-05T09:12:03",
      "finished": "2026-03-05T09:13:31",
      "duration_s": 88.1,
      "groups": [
        {"group": "466/R/B2", "n_frames": 112,
         "masters": {"bias": "20260304/mbias_B2.fits", "...": "..."},
         "skipped": null}
      ],
      "warnings": ["master FLAT (B2, I) is 21 days from science frames"]
    },
    "platesolve": {
      "status": "done",
      "metrics": {"refined": 108, "blind": 2, "skipped": 2}
    }
  }
}
```

Per-stage records carry `status` (`done` / `failed`), timing, stage-specific
`metrics`, the `warnings` emitted while the stage ran, and an `error` field
when the stage failed. The calibrate record lists every group with the
masters it used — or the `skipped` reason when it was not calibrated. The
manifest is also what lets a re-run skip a night that is already done under
the same configuration.

## Header keywords written into the frames

Each stage stamps its provenance into the FITS headers, so a calibrated frame
is self-describing wherever it travels:

| stage | keywords |
|---|---|
| trim | `TRIM`, `TRIMDS` — the trim applied and the data section kept |
| calibrate | `ZEROCOR`, `DARKCOR`, `FLATCOR` — which master corrected the frame (absent when that correction was not applied); `IMAGETYP` normalised |
| platesolve | `PLTSOLVD` (True), `WCSMETH` (refined/blind), `WCSSOLVR` (backend), `WCSRMS` (arcsec), `WCSNMTCH` (matched stars) — plus the WCS itself |

Downstream tools rely on these: mophot's ingest reads `PLTSOLVD`, `WCSRMS`
and `WCSNMTCH` into its own frame table, so the astrometric quality follows
the data without any dependency on the calibration tree's layout.
