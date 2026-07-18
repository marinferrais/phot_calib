# Methods

How the pipeline computes what it computes. See [outputs.md](outputs.md) for
where the results land on disk.

## Master frames

Masters are built per binning (and per readout mode where the instrument
reports one; flats also per filter), whenever at least `nmin` frames of a
kind exist for the night (default 5). The combination arithmetic is delegated
to [eloy](https://github.com/lgrcia/eloy). The master dark is stored as a
rate (ADU/s, its `BUNIT`), so darks of any exposure time calibrate any
science exposure; the master flat is normalised.

**Reuse.** When a night has too few frames of a kind, the pipeline reuses the
nearest-in-time master from a previous night, found in the cumulative master
log. A candidate must match the frame type, binning, filter (for flats),
readout mode and image shape; entries whose file is missing on disk are
skipped. A reused master older than `max_master_age` days (default 14)
triggers a warning — the data is still processed, but the warning lands in
the log and the manifest so you can judge whether the calibration is
trustworthy.

**Which masters are required** is a per-telescope registry key,
`require_masters` (default `["bias", "dark", "flat"]`). A group missing a
*required* master is skipped with a recorded reason. A master that is *not*
required for that telescope (for instance CMOS cameras with no separate bias)
is replaced by its neutral element — 0 for bias and dark, 1 for flat — and
omitted from the provenance keywords.

## Calibration

Science frames are processed per (target, filter, binning) group. Each group
gets the standard correction, applied by eloy:

```
calibrated = (raw − master_bias − exptime · master_dark_rate) / master_flat
```

Outputs are float32, named `<ABBRV>_<datetime>_<filter>.fits` (Windows-safe),
grouped into one folder per target and filter. The masters used are stamped
into each header (`ZEROCOR` / `DARKCOR` / `FLATCOR`).

## Plate solving

The goal is a *validated* WCS in every science frame, at the smallest cost.
The pipeline tries, in order:

1. **Propagated solution.** A night's frames of one field share the
   pointing, so once one frame is solved its solution is used as the prior
   for the next frames (refined, then re-validated per frame). This is why
   even the expensive blind backend is only invoked a handful of times per
   night. `safe_mode` disables propagation and re-derives the field per
   frame — safer for mixed pointings, slower.
2. **Header prior.** Most telescope control software writes an approximate
   WCS at acquisition. When present and usable, it is refined directly —
   no blind solve needed, which also rescues crowded fields.
3. **Blind solve.** Frames with no usable prior are solved from scratch by
   the selected backend: `twirl` (pure Python, excellent on sparse fields)
   using the `ncatalog` brightest Gaia stars in the expected footprint, or
   `astrometry` (astrometry.net, far more robust on dense or saturated
   fields), constrained by the known pixel scale and header pointing.

**Source detection.** Stars are detected with an adaptive threshold: it
starts at `threshold` (default 20) and is lowered automatically until enough
sources are found. Saturated sources and elongated detections (high
eccentricity — trails, blends, cosmetics) are cut before matching; the
`nstars` best detections are used.

**Validation.** Every candidate WCS — refined or blind — must pass the same
quality gate before it is written: at least 30% of the detected sources must
match a Gaia star, and the total match RMS must be at most 2.0 arcsec.
Anything else is rejected with the reason recorded in `platesolve.ecsv`
(`few matches`, `high RMS`), and the frame keeps flowing without a WCS.

**Header hygiene.** Before the accepted WCS is written, the previous
celestial solution (CD/PC matrices, `CDELT`, `CROTA`, SIP terms) is stripped,
so a solved header contains exactly one WCS representation.

**Gaia catalog.** The reference stars are queried once per field from Gaia,
sized to the actual image footprint. In `safe_mode` the catalog is re-queried
per frame.

## Target naming

Directory and file names embed the observed target, resolved through
[rocks](https://github.com/maxmahlke/rocks):

- numbered minor planets use their number: `00466` → `466`;
- unnumbered ones their provisional designation without the space:
  `1997 NC1` → `1997NC1`;
- comets their designation: `0010P` → `10P`;
- anything rocks cannot resolve (GRBs, stars, typos) keeps its raw `OBJECT`
  value, sanitised for the filesystem.

Resolution is memoised per run, works offline against rocks' local index,
and never fails a night: an unresolved name is simply used as-is.
