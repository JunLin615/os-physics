"""Compare transient branches from common, asymmetric physical temperature fields."""
import argparse
import json

import numpy as np

from .feedback_solid import L
from .feedback_solid_adaptive import refine
from .feedback_solid_bdf_coupled import advance
from .feedback_solid_dual_clip import paired, search
from .feedback_solid_intersections import basis
from .feedback_solid_paired_turn import graded_prism
from .feedback_solid_trace_growth import transient_model


def seed(nodes, rise, skew):
    """Linear depth taper with a diagonal gradient, fixed rear at 300 K."""
    if not 0 <= abs(skew) <= rise <= 60-abs(skew):
        raise ValueError("entire starting field must stay within film range")
    x, y, z = np.asarray(nodes).T/L
    return (1-z)*(rise+skew*(x-y))


def study(n=4, depth=2, order=2, watts=2.8, rise=11., skew=2., vertical=2.,
          duration=.0001, blocks=1, tolerance=.01, levels=6, starts=(7., 11., 17.)):
    case = graded_prism(n, depth, 1., vertical)
    lighting = paired(case)
    result = search(n, depth, order, watts, starts, case=case, lighting=lighting)
    H, C, free, heat, _ = transient_model(result, case=case, lighting=lighting)
    nodes = np.asarray(case["structure"]["nodes_m"])[free]
    lookup = {tuple(x): i for i, x in enumerate(nodes)}
    swap = np.array([lookup[y, x, z] for x, y, z in nodes])
    center, _, odd = basis(nodes)
    result.update(vertical=vertical, free_nodes=free.tolist(), duration_s=duration,
                  blocks=blocks, tolerance_K=tolerance, levels=levels, rise_K=rise, paths=[])
    finals = []
    for amplitude in (skew, -skew):
        initial = seed(nodes, rise, amplitude)
        row = dict(skew_K=amplitude, attempts=[], times_s=[0.],
                   midpoint_K=[float(300.+initial[center])],
                   odd_norm_K=[float(np.linalg.norm(odd.T @ initial))])
        result["paths"].append(row)

        def observe(i, state):
            row["times_s"].append(i*duration/blocks)
            row["midpoint_K"].append(float(300.+state[center]))
            row["odd_norm_K"].append(float(np.linalg.norm(odd.T @ state)))

        try:
            final, audit = refine(advance, initial, H, C, heat, duration, blocks,
                                  scales=(1., 1.), observe=observe, tolerance=tolerance,
                                  levels=levels, attempts=row["attempts"])
            imbalance = float(abs(heat(final)-H @ final).max())
            gaps = [float(abs(np.asarray(s["temperature_K"])[free]-300.-final).max())
                    for s in result["candidates"]]
            row.update(audit=audit, imbalance_W=imbalance, free_rises_K=final.tolist(),
                       distances_K=gaps,
                       matches=[i for i, g in enumerate(gaps) if g <= result["separation_K"]
                                and imbalance <= 1e-9])
            if len(row["matches"]) != 1:
                row["selection_unresolved"] = "no unique balanced candidate match"
            finals.append(final)
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    if len(finals) == 2:
        result["reflection_gap_K"] = float(abs(finals[0][swap]-finals[1]).max())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, default in (("n", 4), ("order", 2), ("watts", 2.8), ("rise", 11.),
                          ("skew", 2.), ("vertical", 2.), ("duration", .0001),
                          ("blocks", 1), ("tolerance", .01), ("levels", 6)):
        parser.add_argument("--"+name, type=type(default), default=default)
    parser.add_argument("--depth", type=int, nargs="+", default=[2, 4])
    parser.add_argument("--starts", type=float, nargs="+", default=[7., 11., 17.])
    options = vars(parser.parse_args())
    for depth in options.pop("depth"):
        try:
            data = study(depth=depth, **options)
        except (ValueError, RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
            data = dict(options, depth=depth, unresolved=str(exc))
        print(json.dumps(data, allow_nan=False), flush=True)
