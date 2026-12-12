"""Source detection for plate-solving: clean point sources only."""

import warnings

import numpy as np
from eloy import detection
from tqdm.auto import tqdm


def _stars_detection(data, threshold, opening):
    """eloy's detection without its scikit-image deprecation notice.

    eloy (0.0.11b0) calls ``binary_opening``, deprecated since scikit-image
    0.26 and removed in 0.28 (capped in pyproject.toml). Only that message is
    silenced. Calling ``opening`` ourselves is not equivalent: the two differ
    for even kernels."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*binary_opening.* is deprecated",
                                category=FutureWarning)
        return detection.stars_detection(data, threshold=threshold, opening=opening)


def detect_sources(data, obsparam, nstars, threshold, verbose=False):
    """Detect up to ``nstars`` clean point sources, ranked by peak flux.

    Rejects saturated stars and non-stellar shapes (cosmics, hot columns,
    galaxies, bad blends) whose centroids would not land where the catalog
    predicts, and lowers the detection threshold adaptively until enough
    sources are found (sparse / faint fields).
    """
    saturated = obsparam.get("saturated")
    min_sources = max(nstars, 8)
    thr = float(threshold)
    good = []
    for _ in range(5):
        regions = _stars_detection(data, threshold=thr, opening=2)
        good = []
        for r in regions:
            # skip saturated stars (flat-topped -> unreliable centroid)
            if saturated is not None and r.intensity_max >= saturated:
                continue
            # skip elongated / non-stellar detections
            if r.eccentricity > 0.8:
                continue
            good.append(r)
        if len(good) >= min_sources:
            break
        # too few: lower the threshold and try again (down to a floor)
        if thr <= 3:
            break
        thr = max(thr / 2, 3)
    if verbose and thr != threshold:
        tqdm.write(f"Detection threshold lowered to {thr:g} to reach enough sources")
    # rank by peak flux (robust brightness proxy for unsaturated point sources)
    good = sorted(good, key=lambda r: r.intensity_max, reverse=True)
    return np.array([r.centroid_weighted[::-1] for r in good])[0:nstars]
