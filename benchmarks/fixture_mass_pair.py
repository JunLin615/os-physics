"""Pair evolving and frozen Newmark exposures by a common initial tangent."""
import argparse
import json
from math import fsum

import numpy as np

from .fixture_dynamic import advance, exposure, rest
from .fixture_increment import contact_return
from .fixture_initial_dual import pulls
from .fixture_initial_ramp import prepare, temperatures
from .fixture_pressure import tangent
from .fixture_pressure_replay import replay
from .fixture_ramp_laplace import initial_problem


def terms(weights, common, paths):
    """Pair each case with its own adjoint before subtracting."""
    left, right = weights
    if len(left) != len(right) or any(len(values) != len(left)
                                      for values in (*common.values(), *paths.values())):
        raise ValueError("one weight and one load per endpoint required")
    result = {name: fsum((right[i]-left[i]) @ value for i, value in enumerate(values, 1))
              for name, values in common.items()}
    for name, pairs in paths.items():
        result[name] = fsum(right[i] @ y-left[i] @ x for i, (x, y) in enumerate(pairs, 1))
    return result


def defects(mass, k, dampings, motions, common, paths, probe, dt, gate):
    """Audit each path relative to the stored static state with its own damping."""
    from .fixture_increment import audit

    components = []
    for j, (damping, path) in enumerate(zip(dampings, motions, strict=True)):
        endpoints = []
        rows = []
        for i, (u, v, _) in enumerate(path):
            rows.append(dict(time_s=i*dt, tilt_nrad=probe @ (u-path[0][0]),
                             tilt_rate_nrad_s=probe @ v))
            if i:
                force = sum(x[i-1] for x in common.values())+sum(x[i-1][j] for x in paths.values())
                endpoints.append((k, damping, force))
        nodal = exposure(rows, *gate)["mean_nrad"]
        out = audit(mass, endpoints, [path[0]]*len(path), path, probe, dt, gate, nodal, 0.)
        components.append(out["means_nrad"])
    return {key: components[1][key]-components[0][key]
            for key in ("balance", "displacement", "velocity")}


def compare(run, problem, steps, alpha, beta, audit=False):
    mass, k, _, load, probe, duration = problem["args"]
    gate = problem["gate"]
    dt = duration/steps
    count = (steps+3)//4
    if count*dt < gate[1]:
        count += 1
    fields = temperatures(run, .01, steps)[:count+1]
    bulk = problem["bulk"]
    weights = [{}, {}]
    for a, w in zip((0., alpha), weights):
        pulls(mass, k, a*mass+beta*bulk, probe, dt, count, gate, load_weights=w)
    common = dict(linear=[], remainder=[], static=[])
    paths = dict(elastic=[], damping=[], contact=[])
    motions = [[], []]
    previous = jac = static = None
    changes = []

    def record(state, frame, u):
        nonlocal previous, jac, static
        free = state["free"]
        start = state["initial"][free]
        trace, shape, gap, order = state["cut_law"]
        if frame is None:
            previous = rest(state)
            stop, jac = tangent((trace @ start-gap).reshape(shape), order)
            b = state["B"][:, free]
            force = state["springs"]*state["bilateral"]*(b @ start-state["gaps"])
            static = state["force"][free]-bulk @ start-b.T @ force-trace.T @ stop
        else:
            previous, _, _ = advance(state, previous, frame, 2700., dt, beta_s=beta)
            delta = bulk-frame["bulk"][free][:, free]
            changes.append(delta)
            linear = (.01*len(motions[0])/steps)*load
            common["linear"].append(linear)
            common["static"].append(static)
            common["remainder"].append((frame["force"]-state["force"])[free]+delta @ start-linear)
            paths["elastic"].append([delta @ (v-start) for v in (previous[0], u)])
            contact = []
            for v in (previous[0], u):
                p = trace @ v-gap
                _, current = tangent(p.reshape(shape), order)
                contact.append(contact_return(trace, p, current, jac))
            paths["contact"].append(contact)
        motions[0].append(previous[:3])

    replay(run, fields, dt, 2700., alpha, beta, observe=record, motion=motions[1])
    rows = []
    for i, (left, right) in enumerate(zip(*motions, strict=True)):
        rows.append(dict(time_s=i*dt, tilt_nrad=probe @ (right[0]-left[0]),
                         tilt_rate_nrad_s=probe @ (right[1]-left[1])))
        if i:
            paths["damping"].append([beta*(changes[i-1] @ v[1]) for v in (left, right)])
    direct = exposure(rows, *gate)["mean_nrad"]
    values = terms(weights, common, paths)
    discrepancy = direct-fsum(values.values())
    out = dict(steps=steps, live_nrad=direct, terms_nrad=values,
               live_minus_frozen_nrad=direct-values["linear"], unreconstructed_nrad=discrepancy)
    if audit:
        dampings = (beta*bulk, alpha*mass+beta*bulk)
        parts = defects(mass, k, dampings, motions, common, paths, probe, dt, gate)
        out.update(defects_nrad=parts, after_defects_nrad=discrepancy-fsum(parts.values()),
                   mantissa_bits=np.finfo(np.longdouble).nmant+1)
    return out


def check(steps=(32, 64, 128), beta=0., audit=False):
    if not steps or any(type(n) is not int or n < 1 for n in steps) or not 0 <= beta < np.inf:
        raise ValueError("positive step counts and nonnegative bulk damping required")
    run = prepare()
    if "unresolved" in run:
        return run
    problem = initial_problem(run)
    if "unresolved" in problem:
        return problem
    run = dict(run, tolerance_N=1.e-11, dynamic_tolerance_N=1.e-14)
    cases = []
    for n in steps:
        try:
            cases.append(compare(run, problem, n, 635.18, beta, audit))
        except ArithmeticError as exc:
            cases.append(dict(steps=n, unresolved=str(exc)))
    return dict(alpha_per_s=635.18, beta_s=beta, cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, nargs="+", default=[32, 64, 128])
    p.add_argument("--beta", type=float, default=0.)
    p.add_argument("--audit", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
