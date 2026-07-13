"""Pure plate-solving library (DESIGN.md §10).

Import-safe, side-effect-free building blocks consumed by the
``fits_platesolve`` orchestrator: source detection with quality cuts
(:mod:`.detect`), WCS refinement from priors and the acceptance gate
(:mod:`.refine`), and the field geometry / blind-solve backends — twirl and
astrometry.net (:mod:`.backends`).
"""
