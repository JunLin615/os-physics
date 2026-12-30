"""Drive a released moving-prism state across a piecewise-linear power cycle."""
import argparse
import json

import numpy as np

from .feedback_solid_dual_clip import paired, symmetric_prism
from .feedback_solid_intersections import basis, release, scan
from .feedback_solid_select import integrate
from .feedback_solid_trace_growth import transient_model


def cycle(result, power, duration, counts, ranks):
    if not power or not all(0 < w < np.inf for w in power):
        raise ValueError("positive finite power knots required")
    watts = result["incident_W"]
    states = sorted(result["candidates"], key=lambda r: r["peak_K"])
    case = symmetric_prism(result["n"], result["depth"])
    H, C, free, heat, _ = transient_model(result, case=case, lighting=paired(case))
    center, _, odd = basis(np.array(case["structure"]["nodes_m"])[free])
    rises = [np.array(s["temperature_K"])[free]-300. for s in states]
    paths = []
    for rank in ranks:
        for count in counts:
            row = dict(rank=rank, steps_per_leg=count, legs=[])
            paths.append(row)
            if not 0 <= rank < len(states):
                row["unresolved"] = "missing initial candidate"
                continue
            current = rises[rank]
            previous = watts
            try:
                if abs(heat(current)-H @ current).max() > 1e-9:
                    raise ValueError("initial heat imbalance")
                for target in power:
                    current, info = integrate(current, H, C, heat, duration, count,
                                              scales=(previous/watts, target/watts))
                    leg = dict(info, incident_W=target, peak_K=float(300.+current.max()),
                               center_K=float(300.+current[center]),
                               odd_norm_K=float(np.linalg.norm(odd.T @ current)),
                               imbalance_W=float(abs(heat(current)*(target/watts)-H @ current).max()),
                               free_rises_K=current.tolist())
                    if target == watts:
                        leg["distance_K"] = [float(abs(current-x).max()) for x in rises]
                    row["legs"].append(leg)
                    previous = target
            except (RuntimeError, ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row.update(unresolved=str(exc), failed_leg=len(row["legs"]))
    return dict(paths=paths, leg_s=duration, targets_W=power, free_nodes=free.tolist(),
                peaks_K=[s["peak_K"] for s in states])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=6)
    parser.add_argument("--depth", type=int, default=4)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--rises", type=float, nargs="+", default=[8., 9., 12., 13., 16., 17.])
    parser.add_argument("--watts", type=float, default=2.8)
    parser.add_argument("--power", type=float, nargs="+", default=[3.6, 2.8, 2., 2.8])
    parser.add_argument("--duration", type=float, default=.001)
    parser.add_argument("--counts", type=int, nargs="+", default=[16, 32])
    parser.add_argument("--ranks", type=int, nargs="+", default=[0, 2])
    args = parser.parse_args()
    result = release(scan(args.n, args.depth, args.order, args.rises), args.watts, skew=0.)
    result["cycle"] = cycle(result["released"], args.power, args.duration, args.counts, args.ranks)
    print(json.dumps(result, allow_nan=False))
