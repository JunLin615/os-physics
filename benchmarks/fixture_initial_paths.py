"""Cross two initial equilibrium tolerances with their saved temperature histories."""
import argparse
import json

import numpy as np

from .fixture_dynamic import exposure
from .fixture_patch_pulse import compare, redistribute, study
from .fixture_pressure_replay import delta, replay


def split(reference, motion, thermal, both):
    """Corner order is (initial, thermal) = 00, 10, 01, 11."""
    return dict(motion=delta(motion, reference), thermal=delta(thermal, reference),
                interaction=delta(delta(both, thermal), delta(motion, reference)),
                total=delta(both, reference))


def paths(layers, substeps, depth, initial_N, dynamic_N, alpha, beta):
    pulse = redistribute((20, 4, layers), 1.e-7)
    run = study("P1", 2, layers, 1, 2, trilinear=True, heater_W=1.e-5,
                include_temperature=True, initial_delta_K=np.full(len(pulse), .1), cut_order=12)
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"], stage="preparation")
    runs = [dict(run, tolerance_N=tol, dynamic_tolerance_N=dynamic_N) for tol in initial_N]
    controls = []
    for case in runs:
        data = {}
        result = compare(case, pulse, 2*substeps, 6.e-6, pulse_steps=substeps, control=data,
                         mass="consistent", density=2700., heat_space_order=4, front_depth=depth,
                         alpha_per_s=alpha, beta_s=beta)
        if "unresolved" in result:
            return dict(unresolved=result, initial_N=case["tolerance_N"], stage="live")
        controls.append(data)
    a, b = controls
    if not np.array_equal(a["initial"], b["initial"]):
        raise ValueError("initial temperatures must match")
    traces, closure = {}, {}
    for key, source in (("base", "baseline"), ("full", "perturbed")):
        try:
            corners = [replay(case, [c["initial"], *c[key]], 6.e-6/(2*substeps), 2700.,
                              alpha, beta) for c in controls for case in runs]
        except ArithmeticError as exc:
            return dict(unresolved=str(exc), stage="replay", path=key)
        traces[key] = split(*corners)
        closure[key] = [delta(c[source], path) for c, path in zip(controls, corners[::3])]
    traces["contrast"] = {k: delta(v, traces["base"][k]) for k, v in traces["full"].items()}
    return dict(initial_contact=[c["baseline"][0]["initial_contact"] for c in controls],
                thermal_change_K={k: [float(np.max(abs(x-y))) for x, y in zip(a[k], b[k], strict=True)]
                                  for k in ("base", "full")},
                replay_discrepancy=closure, traces=traces)


def check(substeps=4, depth=3, initial_N=(1.e-11, 1.e-8), dynamic_N=1.e-11,
          alpha=635.18, beta=1.02558e-6, gate=(5.e-7, 1.5e-6)):
    if (type(substeps) is not int or substeps < 1 or type(depth) is not int or depth < 0
            or len(initial_N) != 2 or not all(0 < t < np.inf for t in (*initial_N, dynamic_N))
            or not 0 <= gate[0] < gate[1] <= 6.e-6):
        raise ValueError("check step count, depth, tolerances and gate")
    rows = [dict(thermal_layers=n, **paths(n, substeps, depth, initial_N, dynamic_N, alpha, beta))
            for n in (1, 2)]
    report = dict(substeps=substeps, depth=depth, initial_N=initial_N, dynamic_N=dynamic_N,
                  alpha_per_s=alpha, beta_s=beta, gate_s=gate, rows=rows)
    if any("unresolved" in r for r in rows):
        return dict(report, unresolved="incomplete paths")
    for r in rows:
        r["windows"] = {name: {k: exposure(v, *gate) for k, v in paths.items()}
                        for name, paths in r["traces"].items()}
    a, b = (r["traces"]["contrast"] for r in rows)
    return dict(report, layer_difference={k: exposure(delta(b[k], a[k]), *gate) for k in a})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--substeps", type=int, default=4)
    p.add_argument("--depth", type=int, default=3)
    p.add_argument("--initial-N", type=float, nargs=2, default=(1.e-11, 1.e-8))
    p.add_argument("--dynamic-N", type=float, default=1.e-11)
    p.add_argument("--gate", type=float, nargs=2, default=(5.e-7, 1.5e-6))
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
