"""Replay retained and omitted parts of an initial equilibrium error at fixed temperature."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from .fixture_dynamic import advance, exposure
from .fixture_initial_paths import split
from .fixture_initial_dual import pulls, tail
from .fixture_patch_pulse import study
from .fixture_pressure_replay import delta
from .fixture_transfer import GAP, SIZE, _mechanical, basis, mesh


def project(stiffness, mass, change, counts, *, dual=None):
    """Mass-orthogonal truncations of the initial displacement change."""
    if (not counts or any(type(n) is not int or not 0 < n < len(change) for n in counts)
            or len(set(counts)) != len(counts)):
        raise ValueError("distinct positive retained counts below free dimension required")
    eig, vectors = eigh(stiffness, mass, subset_by_index=(0, max(counts)))
    if eig[0] <= 0:
        raise ArithmeticError("nonpositive initial tangent")
    weights = vectors.T @ (mass @ change)
    for n in counts:
        if eig[n]-eig[n-1] <= 1.e-8*eig[n]:
            yield n, None, dict(unresolved="cut intersects a mode cluster")
            continue
        low = vectors[:, :n] @ weights[:n]
        high = change-low
        metrics = dict(cut_Hz=(np.sqrt(eig[n-1:n+1])/(2*np.pi)).tolist(),
                       omitted_mass_norm_sq_kg_m2=float(high @ (mass @ high)),
                       cross_kg_m2=float(low @ (mass @ high)))
        if dual is not None:
            sparse_mass, gradients = dual
            metrics["tangent"] = {steps: tail(sparse_mass, vectors[:, :n], change, pair)
                                  for steps, pair in gradients.items()}
        yield n, low, metrics


def propagate(state, change, dt, steps, alpha, beta):
    """Zero initial velocity and acceleration, then full-coordinate contact dynamics."""
    free = state["free"]
    probe = state["probe_dofs"]
    u = state["initial"].copy()
    u[free] += change
    active = state["bilateral"] | (state["B"] @ u > state["gaps"])
    v = np.zeros_like(u)
    previous = u[free], v[free], v[free], active
    rows = []
    for i in range(steps+1):
        if i:
            previous, u, _ = advance(state, previous, state, 2700., dt,
                                     alpha_per_s=alpha, beta_s=beta)
            v[free] = previous[1]
        a, b = u[probe]
        c, d = v[probe]
        rows.append(dict(time_s=i*dt, tilt_nrad=(a-b)/.008*1.e9,
                         tilt_rate_nrad_s=(c-d)*1.e9/.008))
    return rows


def check(layers=1, counts=(8, 32, 128), steps=8, dynamic_N=1.e-11,
          alpha=635.18, beta=1.02558e-6, gate=(5.e-7, 1.5e-6), tangent_steps=()):
    if (type(layers) is not int or layers < 1 or type(steps) is not int or steps < 1
            or not 0 < dynamic_N < np.inf):
        raise ValueError("positive counts and force tolerance required")
    if (any(type(s) is not int or s < 1 for s in tangent_steps)
            or len(set(tangent_steps)) != len(tangent_steps)):
        raise ValueError("distinct positive tangent step counts required")
    run = study("P1", 2, layers, 1, 2, trilinear=True, heater_W=1.e-5,
                include_temperature=True, initial_delta_K=np.full(105*(layers+1), .1), cut_order=12)
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"], stage="preparation")
    coords = np.asarray(mesh(run["mechanical"], SIZE, "bench")["nodes_m"])
    offset = 300.-299.98
    temp = (np.asarray(run["thermal_delta_K"])+offset)-offset
    field = basis(coords, run["thermal"], "P1") @ temp
    states = [{}, {}]
    out = dict(thermal_layers=layers, steps=steps, dynamic_N=dynamic_N, gate_s=gate,
               alpha_per_s=alpha, beta_s=beta, initial_N=[1.e-11, 1.e-8], rows=[])
    try:
        for state, tol in zip(states, out["initial_N"]):
            _mechanical("P1", field, dict(plane=1, layers=2, gap_nm=GAP), run["depth"],
                        trilinear=True, reverse_z=run["reverse_z"], linearization=state,
                        cut_order=12, tolerance_N=tol)
        ref, alt = states
        free = ref["free"]
        ref["tolerance_N"] = dynamic_N
        change = (alt["initial"]-ref["initial"])[free]
        mass = 2700.*ref["volume"][free][:, free].toarray()
        stiffness = ref["stiffness"][free][:, free].toarray()

        def solve(shift):
            return propagate(ref, shift, 6.e-6/steps, steps, alpha, beta)

        base, both = solve(0.), solve(change)
        out.update(free=len(free), initial_change_nrad=delta(both, base)[0]["tilt_nrad"],
                   mass_norm_sq_kg_m2=float(change @ (mass @ change)))
        dual = None
        if tangent_steps:
            sparse_mass = 2700.*ref["volume"][free][:, free]
            tangent = ref["stiffness"][free][:, free]
            damping = alpha*sparse_mass+beta*ref["bulk"][free][:, free]
            probe = np.zeros_like(ref["initial"])
            probe[ref["probe_dofs"]] = [1.e9/.008, -1.e9/.008]
            dual = sparse_mass, {s: pulls(sparse_mass, tangent, damping, probe[free],
                                          6.e-6/s, s, gate) for s in tangent_steps}
        for n, low, metrics in project(stiffness, mass, change, counts, dual=dual):
            row = dict(retained=n, **metrics)
            out["rows"].append(row)
            if low is not None:
                retained, omitted = solve(low), solve(change-low)
                parts = split(base, retained, omitted, both)
                traces = dict(retained=parts["motion"], omitted=parts["thermal"],
                              interaction=parts["interaction"], total=parts["total"],
                              truncation=delta(both, retained))
                row.update(traces=traces, windows={k: exposure(v, *gate) for k, v in traces.items()})
        if any("unresolved" in r for r in out["rows"]):
            out.update(unresolved="incomplete projection")
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        out.update(unresolved=str(exc))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--layers", type=int, default=1)
    p.add_argument("--counts", type=int, nargs="+", default=(8, 32, 128))
    p.add_argument("--tangent-steps", type=int, nargs="+", default=())
    p.add_argument("--steps", type=int, default=8)
    p.add_argument("--dynamic-N", type=float, default=1.e-11)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
