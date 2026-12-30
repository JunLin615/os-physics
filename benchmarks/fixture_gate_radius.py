"""Bracket the timing radius preserving a requested layer sign pattern."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .fixture_gate_signs import check_overlap
from .fixture_gate_width import bounds


def bracket(a, b, start_s, width_s, small_s, large_s, *, signs=(-1, 1, -1),
            iterations=16, budget=128, tolerance_nrad=1.e-14):
    """Vary start by ±r and length by [0,r] at all three resolutions."""
    if any("unresolved" in run for run in (a, b)):
        return dict(unresolved="incomplete time histories")
    check_overlap(a, b)
    center, width, left, right = map(F, (start_s, width_s, small_s, large_s))
    if (not 0 < left < right or len(signs) != 3 or not all(v in (-1, 1) for v in signs)
            or type(iterations) is not int or iterations < 0):
        raise ValueError("expected increasing positive radii, three signs and nonnegative iteration count")
    steps = [a["substeps"]*k for k in (2, 4, 8)]
    out = dict(axis=a["axis"], signs=signs, total_steps=steps, start_s=start_s, width_s=width_s,
               tolerance_nrad=tolerance_nrad, budget=budget, trials=[])

    def trial(radius):
        margins = []
        for i, (run, sign) in enumerate(zip((a, a, b), signs)):
            contrast = "space_at_coarse_time" if i == 0 else "space_at_fine_time"
            d = bounds(run["angle_traces"], center-radius, center+radius, width, width+radius,
                       contrast=contrast, budget=budget, tolerance_nrad=tolerance_nrad)
            if sign > 0:
                interval, gate = d["minimum_nrad"], d["sampled_min_endpoints_s"]
            else:
                interval = [-v for v in reversed(d["maximum_nrad"])]
                gate = d["sampled_max_endpoints_s"]
            margins.append(dict(worst_nrad=interval, endpoints_s=gate, splits=d["splits"],
                                extrema_unresolved=d.get("unresolved")))
        status = ("preserved" if all(m["worst_nrad"][0] > 0 for m in margins)
                  else "violated" if any(m["worst_nrad"][1] <= 0 for m in margins)
                  else "unresolved")
        out["trials"].append(dict(radius_s=str(radius), status=status, levels=margins))
        return status

    low, high = trial(left), trial(right)
    if low != "preserved" or high != "violated":
        return dict(out, unresolved="no verified initial bracket")
    for _ in range(iterations):
        mid = (left+right)/2
        status = trial(mid)
        if status == "preserved":
            left = mid
        elif status == "violated":
            right = mid
        else:
            out["unresolved"] = "intermediate sign undecided"
            break
    out["threshold_s"] = _range([left, right])
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2)
    for k in ("start_s", "width_s", "small_s", "large_s"):
        p.add_argument(k, type=float)
    p.add_argument("--signs", type=int, nargs=3, default=(-1, 1, -1))
    p.add_argument("--iterations", type=int, default=16)
    p.add_argument("--budget", type=int, default=128)
    p.add_argument("--tolerance-nrad", type=float, default=1.e-14)
    settings = vars(p.parse_args())
    runs = []
    for file in settings.pop("files"):
        with open(file, encoding="utf8") as stream:
            runs.append(json.load(stream))
    print(json.dumps(bracket(*runs, **settings), allow_nan=False))
