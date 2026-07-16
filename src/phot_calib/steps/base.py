"""The night context every stage runs against (DESIGN.md §4).

Each stage is a function ``run_<stage>(ctx, rec)`` in ``steps/``: ``ctx``
carries the night paths, the resolved options and the in-memory products of
the earlier stages; ``rec`` is the stage's manifest record (for metrics).
``pc run`` chains the stages; each is also callable alone through the
per-stage subcommands (``pc masters <night>`` ...) — ingest and trim are
cheap and always re-run to rebuild the state the later stages need.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from phot_calib.manifest import Manifest
from phot_calib.steps.masters import MAX_MASTER_AGE_DAYS


@dataclass
class Options:
    """Resolved knobs of one night run (defaults = the historical CLI flags)."""

    display: bool = False
    plate_solve: bool = False
    safe_mode: bool = False
    nstars: int = 15
    ncatalog: int = 30
    threshold: float = 20
    interactive: bool = False
    telescopes_path: str | None = None
    nmin: int = 5
    max_master_age: float = MAX_MASTER_AGE_DAYS
    video: bool = True
    fps: int = 5
    solver: str = "twirl"
    astrometry_cache: str | None = None


@dataclass
class Context:
    """Night paths + options + the products the stages hand each other."""

    dir_dataraw: Path
    options: Options
    manifest: Manifest

    # night tree, derived from dir_dataraw (<obs>/dataraw/<night>)
    dir_datacalib: Path = None
    dir_datatrim: Path = None
    obs_root: Path = None

    # stage products (ingest/trim fill these; later stages consume them)
    traw: object = None  # night table, raw filenames + file_trimmed/file_calib
    twork: object = None  # working table: effective (trimmed) files + sizes
    obsparam: dict | None = None  # resolved telescope parameters
    date_obs: str | None = None  # night date (YYYY-MM-DD)
    logfile_mcalibs: Path = None  # cumulative master log (ECSV)
    tprod_path: Path = None  # the per-frame night table product
    files_calib_list: list = field(default_factory=list)  # per group

    @classmethod
    def for_night(cls, dir_dataraw: Path, options: Options, manifest: Manifest) -> Context:
        """Derive the night tree from the raw night directory.

        The layout contract (<observatory>/dataraw/<night>) is validated by
        the caller before the manifest exists; here it is assumed.
        """
        dir_dataraw = Path(dir_dataraw)
        obs_root = dir_dataraw.parents[1]
        return cls(
            dir_dataraw=dir_dataraw,
            options=options,
            manifest=manifest,
            dir_datacalib=obs_root / "datacalib" / dir_dataraw.name,
            dir_datatrim=obs_root / "datatrim" / dir_dataraw.name,
            obs_root=obs_root,
        )
