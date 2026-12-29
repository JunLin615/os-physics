"""Compare switched bath excursions at fixed initial fields for mixed capacities."""
import argparse
import json

import numpy as np
from scipy.optimize import brentq, root

from .shoe_face import equations, study
from .shoe_face_rates import integrate
from .shoe_tree import FAILURES


def excursion(start_K, bath_K, samples_K):
    """Departure from the nodal and bath envelope at the start of this hold."""
    lo, hi = min(min(start_K), bath_K), max(max(start_K), bath_K)
    return dict(range_K=[float(np.min(samples_K)), float(np.max(samples_K))],
                above_K=float(max(0., np.max(samples_K)-hi)),
                below_K=float(max(0., lo-np.min(samples_K))))


def advance(initial_K, fraction, subdivisions):
    """Local implicit continuation, seeded from the preceding state."""
    dt = .25/subdivisions
    state = np.array(initial_K)-300
    rows = []
    for bath in (290., 320., 290.):
        row = dict(bath_K=bath, steps=[])
        rows.append(row)
        start = state+300
        try:
            for _ in range(subdivisions):
                evaluate = equations(state, bath, consistent_fraction=fraction)
                result = root(lambda r: evaluate(r, dt)[0], state, tol=1e-11)
                residual, power, area = evaluate(result.x, dt)
                step = dict(candidate_K=(300+result.x).tolist(), area_m2=area,
                            max_residual_J=float(np.max(abs(residual))), inward_J=float(dt*power.sum()))
                row["steps"].append(step)
                if not result.success or not step["max_residual_J"] < 1e-9:
                    raise RuntimeError(result.message if not result.success else "large residual")
                if not np.all(result.x > -300):
                    raise ValueError("nonpositive temperature")
                step["end_K"] = step.pop("candidate_K")
                state = result.x
            row.update(excursion(start, bath, [s["end_K"] for s in row["steps"]]))
        except FAILURES as exc:
            row["unresolved"] = str(exc)
            break
    return rows


def compare(initial_K, fraction, subdivisions=(1, 4, 16), samples=128, rtol=1e-7):
    if (not 0 <= fraction <= 1 or not subdivisions or
            any(type(n) is not int or n < 1 for n in (*subdivisions, samples))):
        raise ValueError("fraction in [0,1] and positive integer counts required")
    start = np.asarray(initial_K, float)
    if start.shape != (8,) or not np.all(np.isfinite(start) & (start > 0)):
        raise ValueError("eight positive temperatures required")
    report = dict(consistent_fraction=fraction, initial_K=start.tolist(),
                  samples_per_hold=samples, rtol=rtol, implicit=[])
    history = []
    try:
        holds = integrate(start, rtol, consistent_fraction=fraction,
                          observe=history.append)
        for hold, sol in zip(holds, history):
            times = np.linspace(0., .25, samples+1)
            rise = sol(times)[:-1]
            values = rise+300
            hot = np.max(rise, axis=0) > 20.
            hold["crossings"] = []
            for i in np.flatnonzero(hot[:-1] != hot[1:]):
                t = brentq(lambda t: np.max(sol(t)[:-1])-20., times[i], times[i+1])
                hold["crossings"].append(dict(local_s=t, entering=bool(hot[i+1])))
            hold.update(excursion(values[:, 0], hold["bath_K"], values[:, 1:]))
        report["reference"] = holds
    except FAILURES as exc:
        report["reference_unresolved"] = str(exc)
    for n in subdivisions:
        rows = advance(start, fraction, n)
        report["implicit"].append(dict(subdivisions=n, holds=rows))
        for row, ref in zip(rows, report.get("reference", [])):
            if "unresolved" not in row:
                last = row["steps"][-1]
                row.update(end_error_K=float(np.max(abs(np.subtract(last["end_K"], ref["end_K"])))),
                           end_area_error_m2=last["area_m2"]-ref["area_m2"])
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fractions", nargs="+", type=float, default=[0., .5, 1.])
    parser.add_argument("--subdivisions", nargs="+", type=int, default=[1, 4, 16])
    parser.add_argument("--samples", type=int, default=128)
    parser.add_argument("--rtol", type=float, default=1e-7)
    args = parser.parse_args()
    for i, trial in enumerate(study()["trials"]):
        for f in args.fractions:
            row = dict(index=i, trial=trial, consistent_fraction=f)
            if "end_K" in trial:
                row.update(compare(trial["end_K"], f, args.subdivisions, args.samples, args.rtol))
            print(json.dumps(row, allow_nan=False), flush=True)
