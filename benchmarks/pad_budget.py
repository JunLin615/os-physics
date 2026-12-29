"""Frozen pad refinements at a second pulse power and two heat partitions."""
import argparse
import json
import math
from itertools import combinations

if __package__:
    from .pad_exposure import compare, pulse
else:
    from pad_exposure import compare, pulse


def model(pad, n, count, watts, share, tolerance_K, **mesh):
    return dict(pulse(pad, n, count, watts=watts, **mesh), friction_heat_to_faces=[share],
                tolerance_K=tolerance_K, tolerance_N=1e-10, report_fill=True)


def interactions(rows):
    """Mixed differences on a complete two-level design, in signed radians."""
    lookup = {frozenset(r["study"].split("+")) if r["study"] != "base" else frozenset(): r
              for r in rows}
    axes = sorted(frozenset().union(*lookup))
    if len(lookup) != 2**len(axes) or len(rows) != len(lookup):
        raise ValueError("require one row per refinement combination")
    effects = {}
    for size in range(2, len(axes)+1):
        for group in combinations(axes, size):
            factors = frozenset(group)
            effects["+".join(group)] = {
                key: math.fsum((-1)**(size-len(subset))*row[key]
                               for subset, row in lookup.items() if subset <= factors)
                for key in ("external_rad", "deposited_rad")}
    return effects


def study(pad, n=2, count=8, watts=.25, tolerance_K=1e-10, *, joint=False):
    if not math.isfinite(tolerance_K) or tolerance_K <= 0:
        raise ValueError("positive finite temperature tolerance required")
    if count < 4 or count % 4 or not math.isfinite(watts) or watts <= 0 or watts == .5:
        raise ValueError("use multiples of four steps per leg and a second positive power other than 0.5 W")
    # Freeze all x cuts before the second pulse, including the sliding interior.
    train = compare(model(pad, n, count, .5, 0., tolerance_K))
    cuts = sorted(set(train["front_m"] + train["slip_band_m"]))
    factors = ["thickness", "time"] + (["local"] if cuts else [])
    levels = len(factors) if joint else 1
    groups = [group for size in range(levels+1) for group in combinations(factors, size)]
    rows = []
    for group in groups:
        label = "+".join(sorted(group)) or "base"
        steps = 2*count if "time" in group else count
        mesh = dict(layers=2*n if "thickness" in group else n,
                    extra_x_m=cuts if "local" in group else [])
        cold, hot = [compare(model(pad, n, steps, watts, share, tolerance_K, **mesh))
                     for share in (0., 1.)]
        a, b = cold["planes"], hot["planes"]
        rows.append(dict(study=label, external_rad=a["reading_rad"], deposited_rad=b["reading_rad"],
                         feedback_rad=b["reading_rad"]-a["reading_rad"],
                         common_rad=b["common_rad"], residual_rad=b["residual_rad"],
                         peak_lu_nnz=hot["peak_lu_nnz"], newton_lu=hot["newton_lu"],
                         worst_balance_J=hot["worst_balance_J"]))
        if label == "time":
            sampled = b["alternate_samples_rad"]
            rows[-1].update(step_shift_rad=sampled-rows[0]["deposited_rad"],
                            shutter_shift_rad=b["reading_rad"]-sampled)
    extra = dict(interactions=interactions(rows)) if joint else {}
    return dict(**extra, pad=pad, n=n, count=count, watts=watts, tolerance_K=tolerance_K,
                training_W=.5, extra_x_m=cuts, rows=rows)


def envelope(inner, outer):
    """Compare worst against best across all sampled variants of each mount."""
    if ("interactions" in inner) != ("interactions" in outer):
        raise ValueError("use the same joint refinement setting")
    if (inner["pad"], outer["pad"]) != ("inner", "outer") or any(
            inner[key] != outer[key] for key in ("n", "count", "watts", "tolerance_K", "training_W")):
        raise ValueError("compare inner and outer under the same study settings")
    def bounds(report):
        values = [row[key] for row in report["rows"] for key in ("external_rad", "deposited_rad")]
        if not values or not all(map(math.isfinite, values)):
            raise ValueError("finite sampled readings required")
        magnitudes = list(map(abs, values))
        return [min(magnitudes), max(magnitudes)], min(values) <= 0 <= max(values)
    (a, cross_a), (b, cross_b) = bounds(inner), bounds(outer)
    return dict(inner_abs_rad=a, outer_abs_rad=b,
                inner_spans_zero=cross_a, outer_spans_zero=cross_b,
                smaller_sampled="inner" if a[1] < b[0] else "outer" if b[1] < a[0] else "unresolved")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=2)
    parser.add_argument("--count", type=int, default=8)
    parser.add_argument("--watts", type=float, default=.25)
    parser.add_argument("--tolerance", type=float, default=1e-10)
    parser.add_argument("--joint", action="store_true", help="run all combinations of refinements")
    args = parser.parse_args()
    reports = [study(pad, args.n, args.count, args.watts, args.tolerance, joint=args.joint)
               for pad in ("inner", "outer")]
    print(json.dumps(dict(reports=reports, comparison=envelope(*reports)), allow_nan=False))
