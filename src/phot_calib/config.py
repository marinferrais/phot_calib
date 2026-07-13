"""Run configuration: sectioned TOML + ``--set`` overrides (DESIGN.md §7).

One optional TOML per run, sections mirroring the pipeline stages, every knob
defaulted — the defaults reproduce the historical CLI flags exactly, so a run
without a config file behaves as before. Precedence: explicit CLI flag >
``--set section.key=value`` > config file > defaults. Per-instrument constants
stay in the observatory registry (``phot_calib.registry``), not here.

NOTE: field annotations must stay real types (no ``from __future__ import
annotations``); ``--set``/TOML value checking reads them via
``dataclasses.fields``.
"""

import tomllib
from dataclasses import dataclass, field, fields
from pathlib import Path


@dataclass
class RunSection:
    """Whole-pipeline toggles."""

    plate_solve: bool = False  # solve WCS of the calibrated frames
    video: bool = True  # MP4 of the calibrated night


@dataclass
class MastersSection:
    nmin: int = 5  # min frames to build a master; fewer -> reuse nearest
    max_master_age: float = 14.0  # warn when a reused master is older (days)


@dataclass
class PlatesolveSection:
    solver: str = "twirl"  # twirl | astrometry
    nstars: int = 15  # detected sources used for matching
    ncatalog: int = 30  # brightest catalog stars for the twirl blind solve
    threshold: float = 20.0  # initial detection threshold (lowered adaptively)
    safe_mode: bool = False  # re-derive the field per frame; no propagation
    astrometry_cache: str = ""  # index-file dir ("" = default cache)


@dataclass
class ReportSection:
    fps: int = 5  # frames per second of the night video


_SECTIONS = {
    "run": RunSection,
    "masters": MastersSection,
    "platesolve": PlatesolveSection,
    "report": ReportSection,
}

TEMPLATE = """\
# phot_calib run configuration.
# Every key is optional and shown at its default; delete what you don't change.
# Override any key at the command line with --set section.key=value.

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
"""


def _check_type(section, key, value, expected, source):
    """Return ``value`` coerced to the field type, or raise ValueError."""
    if expected is bool:
        if isinstance(value, bool):
            return value
    elif expected is float:
        # TOML integers are fine where a float is expected (nmin = 14)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            return float(value)
    elif expected is int:
        if isinstance(value, int) and not isinstance(value, bool):
            return value
    elif isinstance(value, expected):
        return value
    raise ValueError(
        f"{source}: [{section}] {key} expects {expected.__name__}, got {value!r}"
    )


def _coerce_str(section, key, raw, expected, source):
    """Parse a ``--set`` string value into the field type."""
    if expected is bool:
        low = raw.strip().lower()
        if low in ("true", "1", "yes", "on"):
            return True
        if low in ("false", "0", "no", "off"):
            return False
        raise ValueError(f"{source}: [{section}] {key} expects true/false, got {raw!r}")
    try:
        return expected(raw)
    except ValueError:
        raise ValueError(
            f"{source}: [{section}] {key} expects {expected.__name__}, got {raw!r}"
        ) from None


def _field_type(section_obj, section, key, source):
    for f in fields(section_obj):
        if f.name == key:
            return f.type
    known = ", ".join(f.name for f in fields(section_obj))
    raise ValueError(f"{source}: unknown key [{section}] {key} (known: {known})")


@dataclass
class Config:
    """The resolved run configuration (defaults <- TOML <- --set)."""

    run: RunSection = field(default_factory=RunSection)
    masters: MastersSection = field(default_factory=MastersSection)
    platesolve: PlatesolveSection = field(default_factory=PlatesolveSection)
    report: ReportSection = field(default_factory=ReportSection)

    @classmethod
    def load(cls, path=None, sets=()):
        """Build a config from defaults, then ``path`` (TOML, optional), then
        the ``--set`` expressions. Unknown sections/keys fail fast."""
        cfg = cls()
        if path is not None:
            path = Path(path)
            with open(path, "rb") as fh:
                data = tomllib.load(fh)
            for section, values in data.items():
                if section not in _SECTIONS:
                    raise ValueError(
                        f"{path}: unknown config section [{section}] "
                        f"(known: {', '.join(_SECTIONS)})"
                    )
                if not isinstance(values, dict):
                    raise ValueError(f"{path}: [{section}] must be a TOML table")
                target = getattr(cfg, section)
                for key, value in values.items():
                    expected = _field_type(target, section, key, source=str(path))
                    setattr(
                        target,
                        key,
                        _check_type(section, key, value, expected, source=str(path)),
                    )
        for expr in sets:
            cfg.apply_set(expr)
        cfg.validate()
        return cfg

    def apply_set(self, expr):
        """Apply one ``section.key=value`` override (the ``--set`` option)."""
        target_key, sep, raw = expr.partition("=")
        parts = target_key.strip().split(".")
        if not sep or len(parts) != 2:
            raise ValueError(f"--set expects section.key=value, got {expr!r}")
        section, key = parts
        if section not in _SECTIONS:
            raise ValueError(
                f"--set: unknown section {section!r} (known: {', '.join(_SECTIONS)})"
            )
        target = getattr(self, section)
        expected = _field_type(target, section, key, source="--set")
        setattr(target, key, _coerce_str(section, key, raw, expected, source="--set"))

    def validate(self):
        if self.platesolve.solver not in ("twirl", "astrometry"):
            raise ValueError(
                f"[platesolve] solver must be 'twirl' or 'astrometry', "
                f"got {self.platesolve.solver!r}"
            )
        return self

    def run_kwargs(self):
        """Keyword arguments for ``pc_run.run_nights`` derived from the config
        (session-only flags like display/interactive are added by the CLI)."""
        return dict(
            plate_solve=self.run.plate_solve,
            video=self.run.video,
            nmin=self.masters.nmin,
            max_master_age=self.masters.max_master_age,
            solver=self.platesolve.solver,
            nstars=self.platesolve.nstars,
            ncatalog=self.platesolve.ncatalog,
            threshold=self.platesolve.threshold,
            safe_mode=self.platesolve.safe_mode,
            astrometry_cache=self.platesolve.astrometry_cache or None,
            fps=self.report.fps,
        )
