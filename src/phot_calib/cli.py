"""Command-line interface: ``pc <command>`` (DESIGN.md §9).

Argparse and dispatch only — orchestration lives in ``pc_run``, science in the
library modules. Homogeneous with mophot's CLI grammar:

    pc run listraw.txt              all nights listed in the file
    pc run <night_dir>              a single night, no list file needed
    pc ingest|trim|masters|calibrate|platesolve|report <night_dir>
                                    run one stage (ingest/trim re-run first
                                    where needed; earlier products reused)
    pc status <night_dir>           manifest summary
    pc init-config [pc_calib.toml]  write a template run config
    pc log <dir>                    the standalone FITS-log tool
    common: -v (DEBUG console), --set section.key=value, -t/--telescopes FILE

``pc run`` reads an optional run config (``-c/--config``, else a
``pc_calib.toml`` next to the list file / night dir), applies ``--set``
overrides, and keeps a few common toggles as flags. The historical console
scripts remain: ``pc_run`` is a thin alias of ``pc run`` (legacy flags
translated); ``pc_log``, ``pc_trim`` and ``pc_platesolve`` are the standalone
per-file tools with their own flag sets.
"""

import argparse
import sys
import tomllib
from pathlib import Path

from phot_calib import __version__, pc_run
from phot_calib.config import TEMPLATE, Config
from phot_calib.manifest import MANIFEST_NAME, Manifest

DEFAULT_CONFIG_NAME = "pc_calib.toml"

# the per-stage subcommands, in pipeline order (pc_run.ALL_STAGES)
STAGE_NAMES = ("ingest", "trim", "masters", "calibrate", "platesolve", "report")

_STAGE_HELP = {
    "ingest": "stage 1: scan headers, night table, year log",
    "trim": "stage 2: overscan-trimmed working copies",
    "masters": "stage 3: build/reuse master bias/dark/flat",
    "calibrate": "stage 4: calibrate the science frames per group",
    "platesolve": "stage 5: solve WCS of the calibrated frames (implies -ps)",
    "report": "stage 6: calibrated-data log + night video",
}

# subcommands handed verbatim to the standalone tools' own parsers, so their
# flags and --help stay the single source of truth. (trim/platesolve are
# stage subcommands now; the per-file tools keep their pc_trim /
# pc_platesolve aliases.)
_DELEGATED = {
    "log": ("phot_calib.fits_log", "Write the FITS log of a directory"),
}


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)

    # delegated tools first: their own parser handles everything incl. --help
    if argv and argv[0] in _DELEGATED:
        import importlib

        module = importlib.import_module(_DELEGATED[argv[0]][0])
        return module.cli(argv[1:]) or 0

    parser = _build_parser()
    args = parser.parse_args(argv)
    if args.command == "init-config":
        return _init_config(args.path)
    if args.command == "status":
        return _status(args.night)
    if args.command in STAGE_NAMES:
        return _run(args, only=args.command)
    return _run(args, only=None)


def _build_parser() -> argparse.ArgumentParser:
    delegated = "\n".join(f"  pc {name:<12} {desc}" for name, (_, desc) in _DELEGATED.items())
    parser = argparse.ArgumentParser(
        prog="pc",
        description="phot_calib: calibration of astronomical images",
        epilog="standalone tools (own flags, own --help):\n" + delegated,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"phot_calib {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_init = sub.add_parser("init-config", help="write a template run config")
    p_init.add_argument(
        "path",
        nargs="?",
        default=DEFAULT_CONFIG_NAME,
        help=f"output file (default: {DEFAULT_CONFIG_NAME})",
    )

    p_status = sub.add_parser("status", help="print a night's manifest summary")
    p_status.add_argument("night", help="night directory (the dataraw or datacalib one)")

    # flags shared by `pc run` and the per-stage subcommands
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "target",
        help="listraw file (one night folder name per line, # comments) "
        "or a single night directory",
    )
    common.add_argument(
        "-c",
        "--config",
        help="run-config TOML (default: pc_calib.toml next to the target, when present)",
        default=None,
    )
    common.add_argument(
        "--set",
        dest="sets",
        action="append",
        default=[],
        metavar="SECTION.KEY=VALUE",
        help="override any config key (repeatable), e.g. --set platesolve.solver=astrometry",
    )
    common.add_argument(
        "-d",
        "--display",
        action="store_true",
        help="display the master calibration frames",
    )
    common.add_argument(
        "-i",
        "--interactive",
        action="store_true",
        help="prompt to inspect/skip frames with an unreliable WCS",
    )
    common.add_argument(
        "-t",
        "--telescopes",
        default=None,
        help="user observatory TOML (overrides $PHOT_CALIB_TELESCOPES and "
        "~/.config/phot_calib/observatories.toml)",
    )
    common.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0,
        help="DEBUG on the console (INFO is already shown by default)",
    )

    p_run = sub.add_parser(
        "run",
        parents=[common],
        help="calibrate the listed nights (or one night directory)",
    )
    p_run.add_argument(
        "-ps",
        "--plate_solve",
        action="store_true",
        help="enable plate-solving (same as --set run.plate_solve=true)",
    )
    p_run.add_argument(
        "--no-video",
        action="store_true",
        help="skip the night MP4 (same as --set run.video=false)",
    )
    p_run.add_argument(
        "--force",
        action="store_true",
        help="re-run even when the manifest says a night is up to date",
    )
    p_run.add_argument(
        "--from",
        dest="from_stage",
        choices=("masters", "calibrate", "platesolve", "report"),
        default=None,
        help="skip the expensive stages before this one, reusing their "
        "products from disk (ingest and trim always run)",
    )

    for name in STAGE_NAMES:
        p_stage = sub.add_parser(name, parents=[common], help=_STAGE_HELP[name])
        if name == "report":
            # the only stage that makes a video; keep the common --no-video
            # toggle here (other stages use --set run.video=false)
            p_stage.add_argument(
                "--no-video",
                action="store_true",
                help="skip the night MP4 (same as --set run.video=false)",
            )

    return parser


def _init_config(path) -> int:
    path = Path(path)
    if path.exists():
        print(f"pc: refusing to overwrite existing {path}", file=sys.stderr)
        return 2
    path.write_text(TEMPLATE, encoding="utf-8")
    print(f"Wrote template run config to {path}")
    return 0


def _run(args, only=None) -> int:
    target = Path(args.target).resolve()
    if not target.exists():
        print(f"pc: no such file or directory: {target}", file=sys.stderr)
        return 2

    # config: explicit -c, else a pc_calib.toml living next to the data
    config_path = args.config
    if config_path is None:
        default = (target if target.is_dir() else target.parent) / DEFAULT_CONFIG_NAME
        if default.is_file():
            config_path = default
    try:
        cfg = Config.load(config_path, args.sets)
    except (ValueError, OSError, tomllib.TOMLDecodeError) as exc:
        print(f"pc: {exc}", file=sys.stderr)
        return 2

    # explicit toggles win over config file and --set (run-only flags)
    if getattr(args, "plate_solve", False):
        cfg.run.plate_solve = True
    if getattr(args, "no_video", False):
        cfg.run.video = False

    nights = [target] if target.is_dir() else pc_run.read_listraw(target)

    failed = pc_run.run_nights(
        nights,
        display=args.display,
        interactive=args.interactive,
        telescopes_path=args.telescopes,
        verbosity=1 + args.verbose,
        force=getattr(args, "force", False),
        from_stage=getattr(args, "from_stage", None),
        only_stage=only,
        **cfg.run_kwargs(),
    )
    return 1 if failed else 0


def _status(night) -> int:
    """Print the manifest summary for one night (dataraw or datacalib dir)."""
    night = Path(night).resolve()
    candidates = [night / MANIFEST_NAME]
    if night.parent.name == "dataraw":
        candidates.append(night.parent.parent / "datacalib" / night.name / MANIFEST_NAME)
    path = next((c for c in candidates if c.is_file()), None)
    if path is None:
        print(f"pc: no manifest found for {night}", file=sys.stderr)
        return 2
    for line in Manifest.load(path).summary_lines():
        print(line)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
