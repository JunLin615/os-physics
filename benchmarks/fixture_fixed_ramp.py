"""Two prescribed ramps from the same initial mechanical and thermal fields."""
import argparse
import json

import numpy as np
from scipy.sparse import diags

from .fixture_dynamic import exposure
from .fixture_increment import audit, contact_return, propagate
from .fixture_initial_ramp import prepare, temperatures
from .fixture_pressure import tangent
from .fixture_pressure_replay import delta, replay
from .fixture_transfer import GAP, SIZE, basis, mesh, tetra_model
from .fixture_trilinear import assemble


def balance(mass, frame, motion, support, stop):
    """Re-evaluate absolute free-node equilibrium on the stored endpoint."""
    k, d, load = frame
    B, springs, gaps = support
    trace, jac, gap = stop
    u, v, a = (np.asarray(t, np.longdouble) for t in motion)
    return (mass @ a+d @ v+k @ u-load+B.T @ (springs*(B @ u-gaps))
            +trace.T @ (jac @ (trace @ u-gap)))


def sources(old, new, motion, contact):
    """Loads for left operators taken on the second ramp."""
    k, d, f = old
    K, D, F = new
    u, v, _ = motion
    return dict(thermal=F-f, elastic=(k-K) @ u, damping=(d-D) @ v, contact=contact)


def element_changes(run, paths, free, beta):
    """Match replay's rounded mechanical nodal temperatures on both paths."""
    solid = run["mechanical"]
    coords = np.asarray(mesh(solid, SIZE, "bench")["nodes_m"])
    transfer = basis(coords, run["thermal"], "P1")
    settings = dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP)
    body = tetra_model(settings, run["depth"], run["reverse_z"])["structure"]
    for a, b in zip(paths[0][1:], paths[1][1:], strict=True):
        left, right = [transfer @ (field-(300.-299.98)) for field in (a, b)]
        k, f, *_ = assemble(body, right, solid, reference=left)
        change = k[free][:, free]
        yield change, beta*change, f[free]


def check(delta_K=1.e-12, steps=8, dynamic_N=1.e-14, elements=False):
    if (type(steps) is not int or steps < 1 or not np.isfinite(delta_K)
            or not 0 < dynamic_N < np.inf):
        raise ValueError("finite ramp perturbation, positive steps and tolerance required")
    run = prepare()
    if "unresolved" in run:
        return run
    alpha, beta, dt = 635.18, 1.02558e-6, 6.e-6/steps
    gate = 5.e-7, 1.5e-6
    run = dict(run, tolerance_N=1.e-11, dynamic_tolerance_N=dynamic_N)
    fields = [temperatures(run, t, steps) for t in (.01, .01+delta_K)]
    rows, motions, histories = [], [], []

    def record(state, frame, u):
        if frame is None:
            histories.append((state, []))
            return
        free = state["free"]
        k = frame["bulk"][free][:, free]
        d = alpha*(2700.*state["volume"][free][:, free])+beta*k
        trace, shape, gap, order = state["cut_law"]
        p = trace @ u-gap
        _, jac = tangent(p.reshape(shape), order)
        histories[-1][1].append(((k, d, frame["force"][free]), p, jac))

    out = dict(delta_K=delta_K, steps=steps, dynamic_N=dynamic_N, gate_s=gate)
    for path in fields:
        motions.append([])
        try:
            rows.append(replay(run, path, dt, 2700., alpha, beta, observe=record, motion=motions[-1]))
        except ArithmeticError as exc:
            return dict(out, unresolved=str(exc), failed_path=len(rows))
    (state, old), (other, new) = histories
    free = state["free"]
    if (not np.array_equal(state["initial"], other["initial"]) or
            not np.array_equal(free, other["free"]) or not np.array_equal(fields[0][0], fields[1][0])):
        return dict(out, unresolved="initial fields or coordinates differ")
    mass = 2700.*state["volume"][free][:, free]
    B, springs = state["B"][:, free], state["springs"]*state["bilateral"]
    support = B, springs, state["gaps"]
    bilateral = B.T @ diags(springs) @ B
    trace, _, gap, _ = state["cut_law"]
    probe = np.zeros_like(state["initial"])
    probe[state["probe_dofs"]] = [1.e9/.008, -1.e9/.008]
    probe = probe[free]
    increments, records, loads = [], [], []
    if elements:
        changes = element_changes(run, fields, free, beta)
        out["elements"] = True
    for i, ((ref, p, j), (alt, _, J)) in enumerate(zip(old, new, strict=True), 1):
        left, right = (motion[i] for motion in motions)
        a = balance(mass, ref, left, support, (trace, j, gap))
        b = balance(mass, alt, right, support, (trace, J, gap))
        terms = sources(ref, alt, left, contact_return(trace, p, j, J))
        if elements:
            dk, dd, df = next(changes)
            terms.update(thermal=df, elastic=-(dk @ left[0]), damping=-(dd @ left[1]))
        loads.append(terms)
        k, d, _ = alt
        increments.append((k+bilateral+trace.T @ J @ trace, d, sum(terms.values())))
        records.append(dict(time_s=i*dt, reference_N=float(max(abs(a))), changed_N=float(max(abs(b))),
                            difference_N=float(max(abs(b-a))),
                            temperature_K=float(max(abs(fields[0][i]-fields[1][i])))))
    means = {}
    for key in loads[0]:
        frames = [(k, d, term[key]) for (k, d, _), term in zip(increments, loads, strict=True)]
        result = propagate(mass, frames, np.zeros_like(probe), probe, dt, gate)
        means[key] = result["windows"]["combined"]["mean_nrad"]
    observed = exposure(delta(rows[1], rows[0]), *gate)["mean_nrad"]
    report = audit(mass, increments, *motions, probe, dt, gate, observed, sum(means.values()))
    report["means_nrad"]["all_loads"] = report["means_nrad"].pop("contact")
    return dict(out, balance=records, sources_nrad=means, replay_nrad=observed, defects=report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--delta-K", type=float, default=1.e-12)
    parser.add_argument("--steps", type=int, default=8)
    parser.add_argument("--dynamic-N", type=float, default=1.e-14)
    parser.add_argument("--elements", action="store_true")
    print(json.dumps(check(**vars(parser.parse_args())), allow_nan=False))
