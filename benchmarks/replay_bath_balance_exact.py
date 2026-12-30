"""Exact linear re-equilibration at a recorded stop bath temperature and mask."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import lcm
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks.replay_stiffness import exact, gradients, strain
from os_physics import solid, _stops
from os_physics.project import loads


def solve_rows(rows):
    """Positive leading pivots, integer row scaling and exact Bareiss elimination."""
    n = len(rows)
    a = []
    for row in rows:
        scale = lcm(*(v.denominator for v in row))
        a.append([int(scale*v) for v in row])
    previous = 1
    for k in range(n):
        pivot = a[k][k]
        if pivot <= 0:
            raise ValueError("nonpositive leading pivot")
        for i in range(k+1, n):
            for j in range(k+1, n+1):
                value, rem = divmod(a[i][j]*pivot-a[i][k]*a[k][j], previous)
                if rem:
                    raise ArithmeticError("nonintegral update")
                a[i][j] = value
        previous = pivot
    solution = [Q(0)]*n
    for i in reversed(range(n)):
        solution[i] = (Q(a[i][-1])-sum(a[i][j]*solution[j] for j in range(i+1, n)))/a[i][i]
    return solution


def branch(matrix, rhs, samples, active):
    rows = [list(row)+[force] for row, force in zip(matrix, rhs)]
    for index in active:
        normal, spring, gap = samples[index]
        for i, v in normal.items():
            rows[i][-1] += spring*v*gap
            for j, w in normal.items():
                rows[i][j] += spring*v*w
    u = solve_rows(rows)
    d = [sum(v*u[i] for i, v in normal.items())-gap for normal, _, gap in samples]
    return d


def balance(matrix, rhs, samples, active):
    d = branch(matrix, rhs, samples, active)
    if [i for i, value in enumerate(d) if value > 0] != active:
        return None
    return sum((samples[i][1]*d[i] for i in active), Q(0))


def thermal_load(model, temperatures, alpha):
    """Integrate B^T D alpha delta_T with P1 vertex temperatures and constant expansion."""
    force = {}
    for dofs, material in model["cells"]:
        vertices = [d//3 for d in dofs[:12:3]]
        volume, grad = gradients([model["nodes"][v] for v in vertices])
        stress = [sum(Q(v)*a for v, a in zip(row, alpha)) for row in material]
        delta = [temperatures[v] for v in vertices]
        total = sum(delta)
        for i, dof in enumerate(dofs):
            def term(j):
                return sum(s*v for s, v in zip(stress, strain(grad, *divmod(i, 3), j)))
            if len(dofs) == 30:
                value = sum(term(j)*(total+t) for j, t in enumerate(delta))/20
            else:
                value = term(None)*total/4
            force[dof] = force.get(dof, 0)+volume*value
    return force


def system(result):
    structure = result["case"]["structure"]
    fields = result["fields"]
    stop, = structure["stops"]
    if ("gap_m" not in stop or "clip_P1" in stop or structure.get("foundations")
            or structure.get("rollers") or structure.get("midpoint_axes") is not None
            or any("stiffness_law" in m for m in structure["materials"])):
        raise ValueError("requires constant bulk and one sampled unilateral stop")
    delta = np.array(fields["temperature_K"])-result["case"]["reference_K"]
    # Record actual cell tensors and load, before adding the stop.
    original = solid._assemble
    captured = []

    def save(*args, **kwargs):
        row = original(*args, **kwargs)
        captured.append(row)
        return row

    with patch.object(solid, "_assemble", save):
        state = solid.solve(**structure, delta_K=delta)
    (x, k, f, free, cells, edges), = captured
    if any(value != 0 for _, value in structure.get("prescribed_m", [])):
        raise ValueError("requires homogeneous constraints")
    model = dict(nodes=x.tolist(), cells=[[ids.tolist(), d.tolist()] for ids, _, d, _, _ in cells])
    ids = free.tolist()
    truth = exact(model, list(product(ids, repeat=2)))
    bulk = [[truth[i, j] for j in ids] for i in ids]
    stored = [[Q(v) for v in row] for row in k[free][:, free].toarray().tolist()]
    rhs = [Q(v) for v in f[free].tolist()]
    b, areas, _, _ = _stops._samples([stop], x, structure["tetrahedra"], edges, len(f))
    u = np.array(state["displacement_m"]+state.get("mid_displacement_m", [])).ravel()
    active = np.flatnonzero(b @ u > stop["gap_m"]).tolist()
    samples = []
    for row, spring in zip(b[:, free].toarray(), areas*stop["stiffness_N_m3"]):
        samples.append(({i: Q(float(v)) for i, v in enumerate(row) if v},
                        Q(float(spring)), Q(stop["gap_m"])))
    return model, ids, bulk, stored, rhs, samples, active, state


def audit(result, integrate_load=False):
    structure, fields = result["case"]["structure"], result["fields"]
    model, ids, bulk, stored, rhs, samples, active, state = system(result)
    local = balance(stored, rhs, samples, active)
    ideal = balance(bulk, rhs, samples, active)
    if local is None or ideal is None:
        return dict(unresolved="sample mask changed", active=active)
    native = -state["stop_resultants"][0]["normal_force_N"]
    extra = {}
    if integrate_load:
        material, = structure["materials"]
        expansion = material.get("principal_expansion", {})
        if (expansion.get("axes") != np.eye(3).tolist() or "alpha_law" in material
                or any(structure.get("gravity_m_s2", [])) or structure.get("tractions")
                or structure.get("midpoint_loads_N") or np.any(structure.get("loads_N", []))):
            raise ValueError("requires axis-aligned constant expansion and no other loads")
        alpha = list(map(Q, expansion["alpha_per_K"]))+[Q(0)]*3
        temperatures = [Q(v)-Q(result["case"]["reference_K"]) for v in fields["temperature_K"]]
        forces = thermal_load(model, temperatures, alpha)
        complete = balance(bulk, [forces[i] for i in ids], samples, active)
        if complete is None:
            extra = dict(load_unresolved="sample mask changed")
        else:
            extra = dict(integrated_load_N=float(complete), load_shift_N=float(complete-ideal),
                         combined_shift_N=float(complete-Q(native)))
    return dict(**extra, active=active, free=len(ids), native_N=native, stored_N=float(local),
                integrated_N=float(ideal), solve_shift_N=float(local-Q(native)),
                bulk_shift_N=float(ideal-local), total_shift_N=float(ideal-Q(native)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--integrate-load", action="store_true")
    args = parser.parse_args()
    print(json.dumps(audit(loads(args.project.read_text())["fields"]["result"], args.integrate_load), allow_nan=False))
