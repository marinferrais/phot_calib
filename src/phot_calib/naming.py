"""Target-name resolution and filesystem-safe labels.

Single home for the minor-planet / comet name handling shared by the pipeline
(``fits_log`` builds the number/name log columns; ``pc_run`` names the
per-target calibrated folders and the video title). Keeping it in one module
means the ``rocks`` dependency is imported once and the resolution rules cannot
drift between callers.
"""

import logging
import re

import numpy as np

# optional minor-planet name resolution; callers fall back to the raw OBJECT
# string when it is unavailable.
try:
    import rocks
except ImportError:  # pragma: no cover
    rocks = None
else:
    # rocks logs an ERROR for every designation it cannot identify (comets,
    # GRBs, ...); those are expected in a mixed log, so keep them out of output
    logging.getLogger("rocks").setLevel(logging.CRITICAL)


def is_comet(name):
    """True for a comet designation: periodic (``'10P'``, ``'0010P'``, ``'3D'``)
    or provisional (``'C/2023 A3'``, ``'P/2019 ...'``)."""
    s = str(name).strip()
    return bool(re.match(r"(?i)^0*\d+[PDI]\b", s) or re.match(r"(?i)^[CPDXA]/", s))


def resolve_target(name):
    """Resolve a target to its Horizons id.

    Comets are returned as their designation with leading zeros stripped
    (``'0010P'`` -> ``'10P'``); asteroids are resolved via ``rocks`` when
    available.
    """
    if is_comet(name):
        return re.sub(r"^0+(?=\d)", "", str(name).strip())
    if rocks is not None:
        rid = rocks.id(name)[0]
        if rid is not None:
            return rid
    return name


def format_target_name(name):
    """Human-readable target name.

    Comets keep their designation (``'10P'``); asteroids resolve via ``rocks`` to
    ``'(44) Nysa'`` (``'(164400) 2005 GN59'`` when only a provisional designation
    exists, a bare designation if unnumbered). Falls back to the raw input.
    """
    if is_comet(name):
        return resolve_target(name)
    if rocks is None:
        return str(name)
    try:
        resolved, number = rocks.id(name)
    except Exception:
        return str(name)
    if resolved is None:
        return str(name)
    numbered = number is not None and not np.isnan(number)
    return f"({int(number)}) {resolved}" if numbered else str(resolved)


def target_dirname(name):
    """Folder-safe target label for the calibrated-frame subdirectory.

    Comets keep their designation with leading zeros stripped (``'0010P'`` ->
    ``'10P'``); numbered minor planets use their number (``'00466'`` -> ``'466'``);
    unnumbered objects use their provisional designation with the space removed
    (``'1997 NC1'`` -> ``'1997NC1'``). Falls back to the raw OBJECT string when
    ``rocks`` is unavailable or cannot resolve the name (e.g. GRBs). Any
    character that is invalid in a Windows path component is dropped.
    """
    if is_comet(name):
        label = resolve_target(name)
    elif rocks is not None:
        try:
            resolved, number = rocks.id(name)
        except Exception:
            resolved, number = None, None
        if number is not None and not np.isnan(number):
            label = str(int(number))  # numbered -> its number
        elif resolved is not None:
            label = str(resolved)  # unnumbered -> provisional designation
        else:
            label = str(name)  # unresolved (e.g. GRB) -> raw OBJECT
    else:
        label = str(name)
    # a single path component that is valid on every OS: no spaces, and none
    # of the characters Windows forbids in a file/folder name
    label = str(label).replace(" ", "")
    return re.sub(r'[\\/:*?"<>|]', "", label)


def resolve_object(name):
    """Resolve an OBJECT header value to ``(number, name)`` via ``rocks``.

    ``number`` is the minor-planet number as a string (empty for unnumbered or
    unresolved objects); ``name`` is the resolved name or provisional
    designation, or an empty string when ``rocks`` cannot identify the target
    (comets, GRBs, ...). Returns ``("", "")`` when ``rocks`` is unavailable.
    """
    if rocks is None or not str(name).strip():
        return "", ""
    try:
        resolved, number = rocks.id(name)
    except Exception:
        return "", ""
    if resolved is None:
        return "", ""
    numbered = number is not None and not np.isnan(number)
    return (str(int(number)) if numbered else ""), str(resolved)
