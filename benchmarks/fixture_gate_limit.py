"""Bracket the common jitter radius with a freely chosen exposure center."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .fixture_gate_signs import check_overlap
from .fixture_gate_loss import _jitter, compare


def bracket(original, changed, first_s, last_s, short_s, long_s, small_s, large_s, *,
            signs=(-1, 1, -1, -1), margin_nrad=0., iterations=12, budget=128, width_scale=1.,
            errors_nrad=None, refined=None):
    """Verify a lower witness and an upper exclusion on the stored interpolants."""
    count = 4 if refined is None else 6
    if (len(signs) != count or any(s not in (-1, 1) for s in signs)
            or type(iterations) is not int or iterations < 0
            or not 0 < small_s < large_s or not 0 <= margin_nrad < float("inf")):
        raise ValueError("need one sign per trajectory pair, increasing radii and nonnegative margin and iteration count")
    if not 0 < width_scale < float("inf"):
        raise ValueError("width scale must be positive and finite")
    if errors_nrad is not None and (len(errors_nrad) != count
                                   or not all(0 <= x < float("inf") for x in errors_nrad)):
        raise ValueError("need a finite nonnegative spatial error for each change")
    # Check damping, geometry, pulse and time compatibility once.
    shared = compare(original, changed, first_s, last_s, short_s, short_s, long_s)
    if "unresolved" in shared:
        return shared
    pairs = []
    levels = [2, 4]
    if refined is not None:
        next_a, next_b = refined
        detail = compare(next_a, next_b, first_s, last_s, short_s, short_s, long_s)
        if "unresolved" in detail:
            return detail
        levels.append(8)
    for i, run in enumerate((original, changed)):
        traces = run["angle_traces"]
        pairs.extend([(traces["base"], traces["space"]), (traces["time"], traces["both"])])
        if refined is not None:
            check_overlap(run, refined[i])
            traces = refined[i]["angle_traces"]
            pairs.append((traces["time"], traces["both"]))
    out = dict(losses=shared["losses"], axis=shared["axis"], signs=signs,
               margin_nrad=margin_nrad, trigger_s=[first_s, last_s], width_s=[short_s, long_s],
               total_steps=[k*shared["substeps"] for k in levels], budget=budget, trials=[])

    out["width_scale"] = width_scale
    if errors_nrad is not None:
        # For a fixed sign, the adverse pointwise error is constant.
        # Integrating over any duration gives the same signed loss.
        out["errors_nrad"] = errors_nrad
        pairs = [(coarse, [dict(row, tilt_nrad=F(row["tilt_nrad"])-s*F(e)) for row in fine])
                 for (coarse, fine), s, e in zip(pairs, signs, errors_nrad, strict=True)]

    def check(r):
        w = r*F(width_scale)
        table = _jitter(pairs, (first_s, last_s, short_s, long_s), (r, w),
                        margin_nrad, budget, True, target=signs)
        row = next(x for x in table["patterns"] if x["signs"] == tuple(signs))
        if errors_nrad is not None and "changes_nrad" in row:
            row["adverse_changes_nrad"] = row.pop("changes_nrad")
        out["trials"].append(dict(radius_s=str(r), width_radius_s=str(w), **row))
        return row["status"]

    lo, hi = map(F, (small_s, large_s))
    low, high = check(lo), check(hi)
    if low != "witnessed" or high != "excluded":
        return dict(out, unresolved="no verified initial bracket")
    # A witness at a larger radius works unchanged at any smaller
    # radius. Its box remains in range and every required sign persists.
    for _ in range(iterations):
        mid = (lo+hi)/2
        result = check(mid)
        if result == "witnessed":
            lo = mid
        elif result == "excluded":
            hi = mid
        else:
            out["unresolved"] = "intermediate radius undecided"
            break
    return dict(out, radius_s=_range([lo, hi]),
                width_radius_s=_range([lo*F(width_scale), hi*F(width_scale)]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2)
    for k in ("first_s", "last_s", "short_s", "long_s", "small_s", "large_s"):
        p.add_argument(k, type=float)
    p.add_argument("--refined", nargs=2, help="same two damping settings with twice the substeps")
    p.add_argument("--signs", nargs="+", type=int, default=(-1, 1, -1, -1))
    p.add_argument("--margin-nrad", type=float, default=0.)
    p.add_argument("--iterations", type=int, default=12)
    p.add_argument("--errors-nrad", nargs="+", type=float,
                   help="independent absolute spatial change errors in sign order")
    p.add_argument("--width-scale", type=float, default=1.,
                   help="ratio of width error radius to trigger error radius")
    p.add_argument("--budget", type=int, default=128)
    args = vars(p.parse_args())
    def load(file):
        with open(file, encoding="utf8") as stream:
            return json.load(stream)

    runs = list(map(load, args.pop("files")))
    if args["refined"] is not None:
        args["refined"] = list(map(load, args["refined"]))
    print(json.dumps(bracket(*runs, **args), allow_nan=False))
