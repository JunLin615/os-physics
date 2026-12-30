"""Budget for erasing the discrete preparation contrast by heat relocation."""
import json

import numpy as np

from .shoe_strip_graded import compare


def contrast(slide, close):
    """Worst closure-first minus translation-first and first overlap in either order."""
    low, high = close["lower"], slide["upper"]
    key = "mean_distance_m" if "mean_distance_m" in low else "fraction"
    profiles = [low, high, slide["lower"], close["upper"]]
    if not all(key in p for p in profiles):
        raise ValueError("matching budget units required")
    budgets = np.unique(np.concatenate([p[key] for p in profiles]))

    def values(p):
        return np.interp(budgets, p[key], p["exposure_K"])

    gap = values(low)-values(high)
    separation = np.maximum(gap, values(slide["lower"])-values(close["upper"]))
    crossing = None
    if separation[0] <= 0:
        crossing = 0.
    elif separation[-1] <= 0:
        j = np.flatnonzero(separation <= 0)[0]
        # Use the active side before first overlap. The opposite gap can
        # overtake it inside the interval after the zero.
        active = gap if gap[j-1] > 0 else values(slide["lower"])-values(close["upper"])
        t = active[j-1]/(active[j-1]-active[j])
        crossing = float(budgets[j-1]+t*(budgets[j]-budgets[j-1]))
    return dict(initial_gap_K=float(gap[0]), final_gap_K=float(gap[-1]),
                **{"first_overlap_"+key: crossing},
                slide_J=high["total_J"], close_J=low["total_J"])


def study(steps=4, *, distance=False):
    rows = [compare(first, bins=2, depths=(16,), refinement=2, fractions=[0., .1, 1.],
                    lump_bath=True, theta=.5, axial=True, heat_substeps=steps, timing=True,
                    distance=distance)
            for first in (True, False)]
    timing = [r["cases"][0]["timing"] for r in rows]
    restricted = [r["supported"] for r in timing]
    if any("unresolved" in r for r in restricted):
        result = dict(unresolved=restricted)
    else:
        result = dict(allowed=[r["allowed"] for r in restricted], total=restricted[0]["total"],
                      **contrast(*restricted))
    return dict(steps=steps, pair_exceeded=any(r["pair_exceeded"] for r in rows),
                supported=result, **contrast(*timing))


if __name__ == "__main__":
    for n in (2, 4, 8):
        print(json.dumps(study(n), allow_nan=False))
