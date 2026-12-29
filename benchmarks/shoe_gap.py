"""Which initial gap puts a specified node at zero pressure after one second?"""
import json

import numpy as np
from scipy.optimize import brentq

from os_physics import solve
from .shoe_restart import coupon, reference


def crossing(shape=(2, 2, 1), steps=None, bounds_um=(5., 5.5), start_Pa=0., *, condensed=False):
    """Find a sign change in signed endpoint pressure. No monotonicity assumed."""
    lo, hi = bounds_um
    if not 0 <= lo < hi < np.inf or (steps is not None and (type(steps) is not int or steps < 1)):
        raise ValueError("ordered nonnegative gaps and positive implicit step count required")
    if not 0 <= start_Pa < np.inf or (steps is None and start_Pa):
        raise ValueError("pressure guess only for implicit integration")
    if condensed and steps is not None:
        raise ValueError("condensation applies to the independent ODE only")
    model, node = coupon(*shape)
    mesh = model["structure"]
    trials = []
    row = dict(shape=shape, node=node, steps=steps, condensed=condensed, start_Pa=start_Pa, trials=trials,
               method="DOP853" if steps is None else "implicit")

    def residual(gap_um):
        trial = dict(gap_um=gap_um)
        trials.append(trial)
        gap = gap_um*1e-6
        if steps is None:
            data = reference(mesh, gap_m=gap, watch=node, condensed=condensed)
        else:
            mesh["stops"][0]["gap_m"] = gap
            model["stop_feedback"]["initial_Pa"] = start_Pa
            model.update(times_s=np.linspace(0., 1., steps+1).tolist(), snapshot_indices=[0, steps])
            data = solve(model)["intervals"][-1]["stop_feedback"]
        value = data["signed_pressure_Pa"][data["nodes"].index(node)]
        trial.update(pressure_Pa=value, compression_N=data["compression_N"])
        return value

    try:
        left, right = residual(lo), residual(hi)
        if left*right > 0:
            return dict(row, unresolved="no endpoint pressure bracket")
        ends = {lo: left, hi: right}
        root = brentq(lambda g: ends[g] if g in ends else residual(g), lo, hi, xtol=1e-9)
        if abs(residual(root)) > .1:
            return dict(row, unresolved="pressure residual or branch jump")
        return dict(row, crossing_um=root)
    except RuntimeError as exc:
        return dict(row, unresolved=str(exc))


if __name__ == "__main__":
    for shape, steps in [((2, 2, 1), k) for k in (None, 1, 2, 4)] + [
            ((2, 2, 2), None), ((2, 4, 1), None), ((4, 2, 1), None)]:
        print(json.dumps(crossing(shape, steps)), flush=True)
