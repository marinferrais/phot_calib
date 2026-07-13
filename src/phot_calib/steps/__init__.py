"""Pipeline stages (DESIGN.md §4).

Each module holds one stage's logic; ``pc_run.main`` chains them. The ingest
and trim stages live in :mod:`phot_calib.fits_log` and
:mod:`phot_calib.fits_trim`; plate-solving in :mod:`phot_calib.fits_platesolve`;
the night video in :mod:`phot_calib.viz`.
"""
