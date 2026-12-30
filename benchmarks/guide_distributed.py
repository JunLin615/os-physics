"""Obtain candidate face traces from sampled pressure, verify against continuous springs."""
import argparse
from fractions import Fraction as Q
import json
import numpy as np

from os_physics.guide_front import evaluate
from .guide_relaxation import F, L, W, E, K, system, study
from .guide_traction import check, residual_budget


def candidate(data, initial, count, passes=12):
    """Semismooth Newton steps with uniform midpoint traction samples."""
    if type(count) is not int or count < 1 or type(passes) is not int or passes < 1:
        raise ValueError("positive midpoint count and pass limit required")
    h = np.asarray(data["stiffness_N_m"], float)
    f = np.asarray(data["load_N"], float)
    u = np.asarray(initial, float)
    x = (np.arange(count)+.5)/count
    basis = np.column_stack((1-x, x, 6*x*(x-1), 10*x*(1-x)*(1-2*x)))
    if len(u) == 25:
        basis = np.column_stack((basis, x*(-14+x*(84+x*(-140+70*x)))))
    shape = np.kron(basis, basis)
    gap = float(F*L/(E*W**2))
    k = float(K*W**2/count**2)
    history = []
    for _ in range(passes):
        disp = shape @ u
        signs = (disp > gap).astype(float)-(disp < -gap)
        active = signs != 0
        b = shape[active]
        tangent = h+k*(b.T @ b)
        rhs = f+(k*gap)*(b.T @ signs[active])
        update = np.linalg.solve(tangent, rhs)
        v = shape @ update
        current = (v > gap).astype(float)-(v < -gap)
        force = k*(np.maximum(v-gap, 0.)-np.maximum(-v-gap, 0.))
        defects = h @ update+shape.T @ force-f
        changes = int(np.count_nonzero(current != signs))
        history.append(dict(changes=changes, loaded=int(active.sum()),
                            sampled_residual_N=float(np.max(abs(defects)))))
        u = update
        if not changes:
            break
    return dict(count=count, stable=not changes, trace_m=u.tolist(), history=history)


def verify(row, data, trial, depth):
    # Do not apply the pixel minimum energy argument to this trial.
    u = tuple(map(Q, trial["trace_m"]))
    width = row["axial"]+1
    trace = [u[i:i+width] for i in range(0, len(u), width)]
    evidence = residual_budget(row, data, u, depth)
    radius = evidence["bound"]["radius_N"]
    result = []
    for sign in (1, -1):
        fixed = evaluate(W, K, row["n"], trace, F*L/(E*W**2), direction=sign, depth=depth)
        a, b = fixed["force_N"]
        result.append(dict(fixed_N=[a, b], distributed_N=[max(0, a-radius), b+radius]))
    return dict(**trial, **evidence, faces=result)


def comparison(bias, slope, counts, pixels=16, depth=3, order=3):
    if order not in (3, 4):
        raise ValueError("expected cubic or quartic order")
    row = study(pixels, bias, slope, order, order)
    if not row["verified"]:
        return dict(pixel=row)
    _, data = system(pixels, bias, slope, order, order)
    baseline = check(row, depth)
    trials = [verify(row, data, candidate(data, row["solution_m"], n), depth) for n in counts]
    common = []
    for i, face in enumerate(baseline["faces"]):
        boxes = [face["intersection_N"]]+[t["faces"][i]["distributed_N"] for t in trials]
        lo, hi = max(a for a, _ in boxes), min(b for _, b in boxes)
        common.append([lo, hi] if lo <= hi else None)
    return dict(pixel=row, baseline=baseline, trials=trials, intersection_N=common)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", type=int, nargs="+", default=[64, 128])
    parser.add_argument("--order", choices=(3, 4), type=int, default=3)
    args = parser.parse_args()
    print(json.dumps([comparison(a, b, args.counts, order=args.order)
                      for a, b in ((1, 0), (1, 1), (0, 16), (0, -16))],
                     default=str, allow_nan=False))
