"""Differentiate one prescribed ramp before transferring temperature to the fixture."""
import argparse
import json

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from .fixture_dynamic import exposure
from .fixture_increment import propagate
from .fixture_initial_ramp import prepare, temperatures
from .fixture_pressure import tangent
from .fixture_pressure_replay import delta, replay
from .fixture_transfer import GAP, SIZE, basis, mesh, tetra_model
from .fixture_trilinear import assemble


def direction(counts, fraction):
    """Derivative with respect to the final ramp amplitude in kelvin."""
    xyz = np.asarray(mesh(counts, SIZE, "bench")["nodes_m"])
    return fraction*(xyz[:, 0]/SIZE[0])*(1-xyz[:, 2]/SIZE[2])


def frozen_return(mass, bilateral, initial, records, loads, motion, probe, alpha, beta, dt, gate):
    """Replay the varying tangent with its signed changes as effective loads."""
    bulk0, stop0 = initial
    k, d = bulk0+bilateral+stop0, alpha*mass+beta*bulk0
    half = dt/2
    solve = splu((mass+half*d+half**2*k).tocsc()).solve
    u, v, a = np.zeros((3, len(probe), 4))
    rows = dict(fixed=[], elastic=[], damping=[], contact=[])

    def save(i):
        for key, x, y in zip(rows, probe @ u, probe @ v, strict=True):
            rows[key].append(dict(time_s=i*dt, tilt_nrad=x, tilt_rate_nrad_s=y))

    save(0)
    for i, ((bulk, stop), load, (x, y)) in enumerate(
            zip(records, loads, motion[1:], strict=True), 1):
        trial = u+dt*v+half**2*a
        speed = v+half*a
        delta = bulk0-bulk
        forces = np.column_stack([load, delta @ x, beta*(delta @ y), (stop0-stop) @ x])
        a = solve(forces-k @ trial-d @ speed)
        u, v = trial+half**2*a, speed+half*a
        save(i)
    return {name: exposure(path, *gate)["mean_nrad"] for name, path in rows.items()}


def check(steps=8, checks=(1.e-4, 1.e-6), *, trace=None, frozen=False):
    if (type(steps) is not int or steps < 1 or not all(0 < x < np.inf for x in checks)):
        raise ValueError("positive step count and finite positive perturbations required")
    run = prepare()
    if "unresolved" in run:
        return run
    alpha, beta, dt = 635.18, 1.02558e-6, 6.e-6/steps
    gate = 5.e-7, 1.5e-6
    run = dict(run, tolerance_N=1.e-11, dynamic_tolerance_N=1.e-14)
    fields = temperatures(run, .01, steps)
    solid = run["mechanical"]
    coords = np.asarray(mesh(solid, SIZE, "bench")["nodes_m"])
    transfer = basis(coords, run["thermal"], "P1")
    settings = dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP)
    body = tetra_model(settings, run["depth"], run["reverse_z"])["structure"]
    records, motion = [], []

    def record(state, frame, u):
        if frame is None:
            records.append(state)
            return
        free = state["free"]
        trace, shape, gap, order = state["cut_law"]
        p = trace @ u-gap
        _, jac = tangent(p.reshape(shape), order)
        records.append((frame["bulk"][free][:, free], trace.T @ jac @ trace))

    try:
        replay(run, fields, dt, 2700., alpha, beta, observe=record, motion=motion)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="reference")
    state = records[0]
    free = state["free"]
    mass = 2700.*state["volume"][free][:, free]
    B = state["B"][:, free]
    bilateral = B.T @ diags(state["springs"]*state["bilateral"]) @ B
    probe = np.zeros_like(state["initial"])
    probe[state["probe_dofs"]] = [1.e9/.008, -1.e9/.008]
    frames = []
    for i, (bulk, stop) in enumerate(records[1:], 1):
        theta = transfer @ (fields[i]-(300.-299.98))
        rate = transfer @ direction(run["thermal"], i/steps)
        dk, df, *_ = assemble(body, theta, solid, direction=rate)
        u, v, _ = motion[i]
        load = df[free]-dk[free][:, free] @ (u+beta*v)
        frames.append((bulk+bilateral+stop, alpha*mass+beta*bulk, load))
    tangent_motion = [] if frozen else None
    result = propagate(mass, frames, np.zeros_like(probe[free]), probe[free], dt, gate,
                       motion=tangent_motion)
    if trace is not None:
        trace.extend(result["traces"]["combined"])
    slope = result["windows"]["combined"]["mean_nrad"]
    rows = []
    for h in checks:
        try:
            a, b = [replay(run, temperatures(run, t, steps), dt, 2700., alpha, beta)
                    for t in (.01-h, .01+h)]
        except (ArithmeticError, ValueError) as exc:
            rows.append(dict(step_K=h, unresolved=str(exc)))
            continue
        centered = exposure(delta(b, a), *gate)["mean_nrad"]/(2*h)
        rows.append(dict(step_K=h, centered_nrad_K=centered, minus_tangent_nrad_K=centered-slope))
    out = dict(steps=steps, gate_s=gate, tangent_nrad_K=slope, checks=rows)
    if frozen:
        B, shape, gap, order = state["cut_law"]
        _, jac = tangent((B @ motion[0][0]-gap).reshape(shape), order)
        initial = state["bulk"][free][:, free], B.T @ jac @ B
        terms = frozen_return(mass, bilateral, initial, records[1:], [f for _, _, f in frames],
                              tangent_motion, probe[free], alpha, beta, dt, gate)
        out.update(frozen_terms_nrad_K=terms, tangent_minus_sum_nrad_K=slope-sum(terms.values()))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, default=8)
    p.add_argument("--checks", type=float, nargs="*", default=[1.e-4, 1.e-6])
    p.add_argument("--frozen", action="store_true")
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
