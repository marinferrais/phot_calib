"""Command-line interface: ``pc <command>`` (DESIGN.md §9).

Argparse and dispatch only — orchestration lives in ``pc_run``, science in the
library modules. Homogeneous with mophot's CLI grammar:

    pc run listraw.txt              all nights listed in the file
    pc run <night_dir>              a single night, no list file needed
    pc init-config [pc_calib.toml]  write a template run config
    pc log|trim|platesolve ...      the standalone tools (same args as the
                                    pc_log / pc_trim / pc_platesolve aliases)
    common: -v (DEBUG console), --set section.key=value, -t/--telescopes FILE

``pc run`` reads an optional run config (``-c/--config``, else a
``pc_calib.toml`` next to the list file / night dir), applies ``--set``
overrides, and keeps a few common toggles as flags. The historical console
scripts (``pc_run``, ``pc_log``, ``pc_trim``, ``pc_platesolve``) remain as
aliases with their full flag sets.
"""

import argparse
import sys
import tomllib
from pathlib import Path

from phot_calib import __version__, pc_run
from phot_calib.config import TEMPLATE, Config

DEFAULT_CONFIG_NAME = "pc_calib.toml"

# subcommands handed verbatim to the standalone tools' own parsers, so their
# flags and --help stay the single source of truth
_DELEGATED = {
    "log": ("phot_calib.fits_log", "Write the FITS log of a directory"),
    "trim": ("phot_calib.fits_trim", "Trim the overscan sections of FITS images"),
    "platesolve": ("phot_calib.fits_platesolve", "Plate-solve FITS images"),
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
    return _run(args)


def _build_parser() -> argparse.ArgumentParser:
    delegated = "\n".join(
        f"  pc {name:<12} {desc}" for name, (_, desc) in _DELEGATED.items()
    )
    parser = argparse.ArgumentParser(
        prog="pc",
        description="phot_calib: calibration of astronomical images",
        epilog="standalone tools (own flags, own --help):\n" + delegated,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--version", action="version", version=f"phot_calib {__version__}"
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_init = sub.add_parser("init-config", help="write a template run config")
    p_init.add_argument(
        "path",
        nargs="?",
        default=DEFAULT_CONFIG_NAME,
        help=f"output file (default: {DEFAULT_CONFIG_NAME})",
    )

    p_run = sub.add_parser(
        "run", help="calibrate the listed nights (or one night directory)"
    )
    p_run.add_argument(
        "target",
        help="listraw file (one night folder name per line, # comments) "
        "or a single night directory",
    )
    p_run.add_argument(
        "-c",
        "--config",
        help="run-config TOML (default: pc_calib.toml next to the target, "
        "when present)",
        default=None,
    )
    p_run.add_argument(
        "--set",
        dest="sets",
        action="append",
        default=[],
        metavar="SECTION.KEY=VALUE",
        help="override any config key (repeatable), e.g. --set platesolve.solver=astrometry",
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
        "-d",
        "--display",
        action="store_true",
        help="display the master calibration frames",
    )
    p_run.add_argument(
        "-i",
        "--interactive",
        action="store_true",
        help="prompt to inspect/skip frames with an unreliable WCS",
    )
    p_run.add_argument(
        "-t",
        "--telescopes",
        default=None,
        help="user observatory TOML (overrides $PHOT_CALIB_TELESCOPES and "
        "~/.config/phot_calib/observatories.toml)",
    )
    p_run.add_argument(
        "-v",
        "--verbose",
        action="count",
        default=0,
        help="DEBUG on the console (INFO is already shown by default)",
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


def _run(args) -> int:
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

    # explicit toggles win over config file and --set
    if args.plate_solve:
        cfg.run.plate_solve = True
    if args.no_video:
        cfg.run.video = False

    nights = [target] if target.is_dir() else pc_run.read_listraw(target)

    failed = pc_run.run_nights(
        nights,
        display=args.display,
        interactive=args.interactive,
        telescopes_path=args.telescopes,
        verbosity=1 + args.verbose,
        **cfg.run_kwargs(),
    )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
