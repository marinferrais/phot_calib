"""Target-name resolution and filesystem-safe labels.

The minor-planet / comet resolution rules live once in
:mod:`photsuite_core.naming` (shared with mophot and phot_lightcurves, with
the Jupyter-asyncio guard applied there); this module re-exports them and
adds the phot_calib-specific concern: the folder-safe label used to name the
per-target calibrated directories.

Tests that need to stub ``rocks`` patch ``photsuite_core.naming.rocks``.
"""

import re

from photsuite_core.naming import (  # noqa: F401  (re-exported API)
    format_target_name,
    is_comet,
    resolve_object,
    resolve_target,
)

# NOTE: this module deliberately does NOT mirror photsuite_core.naming.rocks.
# Patching `phot_calib.naming.rocks` would silently do nothing (the shared
# functions consult the core module); patch `photsuite_core.naming.rocks`.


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
    else:
        number, resolved = resolve_object(name)
        if number:
            label = number  # numbered -> its number
        elif resolved:
            label = resolved  # unnumbered -> provisional designation
        else:
            label = str(name)  # unresolved (e.g. GRB) -> raw OBJECT
    # a single path component that is valid on every OS: no spaces, and none
    # of the characters Windows forbids in a file/folder name
    label = str(label).replace(" ", "")
    return re.sub(r'[\\/:*?"<>|]', "", label)
