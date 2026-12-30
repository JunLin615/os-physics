"""Budget for erasing the discrete preparation contrast by heat relocation."""
import json

import numpy as np

from .shoe_strip_graded import compare


def contrast(slide, close):
    """Worst closure-first minus translation-first exposure at matched fractions."""
    low, high = close["lower"], slide["upper"]
    fraction = np.union1d(low["fraction"], high["fraction"])
    gap = (np.interp(fraction, low["fraction"], low["exposure_K"])
           -np.interp(fraction, high["fraction"], high["exposure_K"]))
    crossing = None
    if gap[0] <= 0:
        crossing = 0.
    elif gap[-1] <= 0:
        j = np.flatnonzero(gap <= 0)[0]
        t = gap[j-1]/(gap[j-1]-gap[j])
        crossing = float(fraction[j-1]+t*(fraction[j]-fraction[j-1]))
    return dict(initial_gap_K=float(gap[0]), final_gap_K=float(gap[-1]),
                first_overlap_fraction=crossing,
                slide_J=high["total_J"], close_J=low["total_J"])


def study(steps=4):
    rows = [compare(first, bins=2, depths=(16,), refinement=2, fractions=[0., .1, 1.],
                    lump_bath=True, theta=.5, axial=True, heat_substeps=steps, timing=True)
            for first in (True, False)]
    return dict(steps=steps, pair_exceeded=any(r["pair_exceeded"] for r in rows),
                **contrast(*(r["cases"][0]["timing"] for r in rows)))


if __name__ == "__main__":
    for n in (2, 4, 8):
        print(json.dumps(study(n), allow_nan=False))
