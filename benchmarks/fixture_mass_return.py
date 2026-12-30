"""Pair endpoint force changes with the exposure adjoint under mass damping."""
import argparse
import json
from math import fsum

import numpy as np
from scipy.sparse import diags

from .fixture_dynamic import advance, exposure, rest
from .fixture_increment import contact_return
from .fixture_initial_dual import pulls
from .fixture_initial_ramp import prepare, temperatures
from .fixture_pressure import tangent
from .fixture_pressure_replay import replay


def pair(mass, initial, frames, loads, probe, dt, gate):
    """Contract the two force terms in chronological order after a reverse solve."""
    weights = {}
    pulls(mass, initial, frames[0][1], probe, dt, len(frames), gate,
          endpoints=frames, load_weights=weights)
    if len(loads) != len(weights):
        raise ValueError("one load pair per endpoint required")
    rows = []
    for i, (drag, contact) in enumerate(loads, 1):
        rows.append(dict(time_s=i*dt, damping_nrad=weights[i] @ drag,
                         contact_nrad=weights[i] @ contact))
    damping = [r["damping_nrad"] for r in rows]
    contact = [r["contact_nrad"] for r in rows]
    return dict(rows=rows, positive_damping_nrad=fsum(x for x in damping if x > 0.),
                negative_damping_nrad=fsum(x for x in damping if x < 0.),
                contact_nrad=fsum(contact), combined_nrad=fsum(damping+contact))


def compare(run, steps, alpha, beta):
    dt, gate = 6.e-6/steps, (5.e-7, 1.5e-6)
    count = (steps+3)//4
    if count*dt < gate[1]:
        count += 1
    fields = temperatures(run, .01, steps)[:count+1]
    frames, loads, first, second = [], [], [], []
    previous = None

    def record(state, frame, u):
        nonlocal previous, mass, support, probe, initial
        free = state["free"]
        if frame is None:
            previous = rest(state)
            mass = 2700.*state["volume"][free][:, free]
            B = state["B"][:, free]
            support = B.T @ diags(state["springs"]*state["bilateral"]) @ B
            probe = np.zeros_like(state["initial"])
            probe[state["probe_dofs"]] = [1.e9/.008, -1.e9/.008]
            probe = probe[free]
            initial = state["stiffness"][free][:, free]
        else:
            previous, _, _ = advance(state, previous, frame, 2700., dt, beta_s=beta)
            trace, shape, gap, order = state["cut_law"]
            p, q = (trace @ x-gap for x in (previous[0], u))
            _, old = tangent(p.reshape(shape), order)
            _, new = tangent(q.reshape(shape), order)
            bulk = frame["bulk"][free][:, free]
            frames.append((bulk+support+trace.T @ new @ trace, alpha*mass+beta*bulk))
            loads.append((-alpha*(mass @ previous[1]), contact_return(trace, p, old, new)))
        first.append(previous[:3])

    mass = support = probe = initial = None
    try:
        replay(run, fields, dt, 2700., alpha, beta, observe=record, motion=second)
    except ArithmeticError as exc:
        return dict(steps=steps, unresolved=str(exc))
    rows = [dict(time_s=i*dt, tilt_nrad=probe @ (b[0]-a[0]), tilt_rate_nrad_s=probe @ (b[1]-a[1]))
            for i, (a, b) in enumerate(zip(first, second, strict=True))]
    observed = exposure(rows, *gate)
    result = pair(mass, initial, frames, loads, probe, dt, gate)
    return dict(steps=steps, prefix_steps=count, observed=observed, terms=result,
                observed_minus_combined_nrad=observed["mean_nrad"]-result["combined_nrad"])


def check(steps=(8, 16, 32), alpha=635.18, beta=0.):
    if (not steps or any(type(n) is not int or n < 1 for n in steps)
            or not 0 <= alpha < np.inf or not 0 <= beta < np.inf):
        raise ValueError("positive steps and nonnegative damping required")
    run = prepare()
    if "unresolved" in run:
        return run
    run = dict(run, tolerance_N=1.e-11, dynamic_tolerance_N=1.e-14)
    return dict(alpha_per_s=alpha, beta_s=beta, cases=[compare(run, n, alpha, beta) for n in steps])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, nargs="+", default=[8, 16, 32])
    p.add_argument("--alpha", type=float, default=635.18)
    p.add_argument("--beta", type=float, default=0.)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
