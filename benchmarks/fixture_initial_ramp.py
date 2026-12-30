"""Compare frozen and evolving endpoint tangents under a prescribed temperature ramp."""
import argparse
import json

import numpy as np
from scipy.sparse import diags

from .fixture_dynamic import exposure
from .fixture_initial_dual import pulls
from .fixture_increment import audit, contact_return, propagate
from .fixture_patch_pulse import study
from .fixture_pressure import tangent
from .fixture_pressure_replay import delta, replay
from .fixture_transfer import SIZE, mesh


def prepare():
    return study("P1", 2, 1, 1, 2, trilinear=True, heater_W=1.e-5,
                include_temperature=True, initial_delta_K=np.full(210, .1), cut_order=12)


def temperatures(run, rise_K, steps):
    xyz = np.asarray(mesh(run["thermal"], SIZE, "bench")["nodes_m"])
    start = np.asarray(run["thermal_delta_K"])+(300.-299.98)
    rise = rise_K*(xyz[:, 0]/SIZE[0])*(1-xyz[:, 2]/SIZE[2])
    return [start+rise*(i/steps) for i in range(steps+1)]


def check(rise_K=.01, steps=8, dynamic_N=1.e-14):
    if (type(steps) is not int or steps < 1 or not np.isfinite(rise_K)
            or not 0 < dynamic_N < np.inf):
        raise ValueError("finite ramp, positive steps and tolerance required")
    run = prepare()
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"], stage="preparation")
    fields = temperatures(run, rise_K, steps)
    alpha, beta, dt = 635.18, 1.02558e-6, 6.e-6/steps
    gate = 5.e-7, 1.5e-6
    initial, endpoints = [], []
    contacts, increments, alternate = [], [], []

    def record(state, frame, u):
        if frame is None:
            initial.append(state)
        else:
            free = state["free"]
            trace, shape, gap, order = state["cut_law"]
            penetration = trace @ u-gap
            _, jac = tangent(penetration.reshape(shape), order)
            B = state["B"][:, free]
            bulk = frame["bulk"][free][:, free]
            support = B.T @ diags(state["springs"]*state["bilateral"]) @ B
            k = bulk+support+trace.T @ jac @ trace
            d = alpha*2700.*state["volume"][free][:, free]+beta*bulk
            if len(initial) == 1:
                contacts.append((penetration, jac))
                endpoints.append((k, d))
            else:
                old, previous = contacts[len(increments)]
                increments.append((k, d, contact_return(trace, old, previous, jac)))
                force = contact_return(trace, penetration, previous, jac)
                alternate.append((*endpoints[len(alternate)], force))

    out = dict(rise_K=rise_K, steps=steps, dynamic_N=dynamic_N, gate_s=gate)
    motions = [[], []]
    try:
        a, b = [replay(dict(run, tolerance_N=t, dynamic_tolerance_N=dynamic_N),
                       fields, dt, 2700., alpha, beta, observe=record, motion=path)
                for t, path in zip((1.e-11, 1.e-8), motions, strict=True)]
    except ArithmeticError as exc:
        return dict(out, unresolved=str(exc))
    ref, alt = initial
    free = ref["free"]
    mass = 2700.*ref["volume"][free][:, free]
    stiffness = ref["stiffness"][free][:, free]
    damping = alpha*mass+beta*ref["bulk"][free][:, free]
    probe = np.zeros_like(ref["initial"])
    probe[ref["probe_dofs"]] = [1.e9/.008, -1.e9/.008]
    change = (alt["initial"]-ref["initial"])[free]
    observed = exposure(delta(b, a), *gate)["mean_nrad"]
    for name, frames in (("fixed", None), ("varying", endpoints)):
        g = pulls(mass, stiffness, damping, probe[free], dt, steps, gate, endpoints=frames)
        out[name] = dict(zero_nrad=float(g["zero"] @ change),
                         consistent_nrad=float(g["consistent"] @ change),
                         replay_minus_zero_nrad=float(observed-g["zero"] @ change))
    increment = propagate(mass, increments, change, probe[free], dt, gate)
    mean = increment["windows"]["combined"]["mean_nrad"]
    increment.update(replay_minus_combined_nrad=observed-mean)
    other = propagate(mass, alternate, change, probe[free], dt, gate)
    out["defects"] = audit(mass, increments, *motions, probe[free], dt, gate, observed, mean)
    # Same signed difference with reference operators on the left.
    return dict(out, replay_nrad=observed, increment=increment, reference_matrix=other,
                matrix_choice_nrad=mean-other["windows"]["combined"]["mean_nrad"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rise-K", type=float, default=.01)
    p.add_argument("--steps", type=int, default=8)
    p.add_argument("--dynamic-N", type=float, default=1.e-14)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
