"""Transient bath switch at fixed pressure with moving P1 zero lines."""
import argparse
import json

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu

from .fixture_cuts import quadrature
from .fixture_feedback import study
from .fixture_flux import _tetra
from .fixture_support import extrema
from .fixture_transfer import BATH, GAP, SIZE, _mechanical, _shoe, basis, mesh
from .fixture_weighted import average


def advance(matrix, load, capacity, top, initial, dt, steps, operator, max_iterations=32):
    """Backward Euler with a fixed top and finite active-set iteration.

    Temperatures and load are relative to the new bath. The operator
    must return a boolean mask uniquely determining its Robin matrix.
    """
    if (not 0. < dt < np.inf or type(steps) is not int or steps < 1
            or type(max_iterations) is not int or max_iterations < 1
            or not np.isfinite(capacity).all() or np.any(capacity <= 0.)):
        raise ValueError("expected positive capacity, time step and count")
    free = np.setdiff1d(np.arange(len(initial)), top)
    transient = matrix+diags(capacity/dt)
    t = np.array(initial, dtype=float)
    rows = []
    previous = None
    for step in range(steps):
        rhs = load+capacity/dt*t
        key, robin = operator(t)
        seen = set()
        while True:
            token = key.tobytes()
            if token in seen:
                return dict(history=rows, unresolved="support cycle", failed_step=step+1)
            if len(seen) == max_iterations:
                return dict(history=rows, unresolved="iteration limit", failed_step=step+1)
            seen.add(token)
            if token != previous:
                system = transient+robin
                solve = splu(system[free][:, free].tocsc()).solve
                fixed = system[free][:, top] @ initial[top]
                previous = token
            new = t.copy()
            new[free] = solve(rhs[free]-fixed)
            mask, updated = operator(new)
            if np.array_equal(mask, key):
                break
            key, robin = mask, updated
        residual = system @ new-rhs
        t = new
        rows.append(dict(time_s=(step+1)*dt, iterations=len(seen), direct_nodes=int(key.sum()),
                         extra_W=(robin @ t).sum(), residual_W=abs(residual[free]).max()))
    return dict(history=rows, final=t)


def exponential(matrix, load, capacity, top, initial, duration_s):
    """Direct linear reference on free nodes after subtracting steady state."""
    from scipy.sparse.linalg import expm_multiply

    free = np.setdiff1d(np.arange(len(initial)), top)
    A = matrix[free][:, free]
    steady = splu(A.tocsc()).solve(load[free]-matrix[free][:, top] @ initial[top])
    result = np.array(initial, dtype=float)
    result[free] = steady+expm_multiply(diags(-duration_s/capacity[free]) @ A,
                                        initial[free]-steady)
    return result


def switch(run, plane, bath_K, duration_s, steps, capacity_J_m3K=2.4e6, *, intervals=None, compare_mass=False):
    if "unresolved" in run:
        return dict(unresolved=run["unresolved"])
    if (type(plane) is not int or plane < 1 or not 0 < bath_K < np.inf
            or type(steps) is not int or steps < 1):
        raise ValueError("positive count and absolute bath temperature required")
    if run["method"] != "P1" or run.get("mechanical_temperature") != "Q1":
        raise ValueError("expected P1 thermal and Q1 mechanical temperatures")
    counts, solid = run["thermal"], run["mechanical"]
    temp = np.asarray(run["thermal_delta_K"])
    coords = np.asarray(mesh(solid, SIZE, "bench")["nodes_m"])
    motion = {}
    _mechanical("P1", basis(coords, counts, "P1") @ temp,
                dict(plane=solid[0]//10, layers=solid[2], gap_nm=GAP),
                run["depth"], trace=motion, reverse_z=run["reverse_z"], trilinear=True)
    grid = _shoe(coords, motion, solid[0]//10)
    base, area, points, force = quadrature(grid, "P1", np.lcm(plane, counts[0]//10), 12)
    xyz, K = _tetra(counts, 3)[:2]
    cells = np.asarray(mesh(counts, SIZE, "bench")["tetrahedra"])
    capacity = np.bincount(cells.ravel())*np.prod(SIZE)*capacity_J_m3K/(4*len(cells))
    top = np.flatnonzero(xyz[:, 2] == SIZE[2])
    G, H = (basis(z, counts, "P1") for z in (base, points))
    Q, d, _, B = average(points, force, H, plane)
    matrix = K+G.T @ diags(2500*area) @ G
    flux = 2*run.get("heater_W", 0.)*base[:, 0]/(SIZE[0]**2*SIZE[1])
    load = G.T @ (area*(2500*(BATH-bath_K)+flux))

    def operator(t):
        corners = t.reshape(tuple(np.array(counts)+1), order="F")[-counts[0]//10-1:, :, 0]
        lo, hi = extrema(corners, plane)
        mask = (lo <= 0.) & (hi >= 0.) & (d > 0.)
        raw = H.T @ diags(.4*force*(Q @ mask.astype(float))) @ H
        return mask, raw+B.T @ diags(.4*d*~mask) @ B

    direct = H.T @ diags(.4*force) @ H
    args = matrix, load, capacity, top, temp+(300.-bath_K), duration_s/steps, steps
    reference = advance(*args, lambda t: (d > 0., direct))
    exact = exponential(matrix+direct, load, capacity, top, args[4], duration_s)
    result = advance(*args, operator)
    if intervals is not None:
        from .fixture_events import crossings
        ids = np.arange(len(temp)).reshape(tuple(np.array(counts)+1), order="F")
        shoe = ids[-counts[0]//10-1:, :, 0].ravel()
        result["direct_events"] = crossings(matrix+direct, load, capacity, top, args[4],
                                            shoe, duration_s, intervals)
        if compare_mass:
            result["consistent_events"] = crossings(matrix+direct, load, capacity, top, args[4],
                                                     shoe, duration_s, intervals, cells=cells)
    elif compare_mass:
        raise ValueError("capacity comparison requires event intervals")
    result["direct_time_error_K"] = abs(reference["final"]-exact).max()
    result["exponential_W"] = (direct @ exact).sum()
    if "final" in result:
        result["max_delta_K"] = abs(result.pop("final")-reference["final"]).max()
    result.update(steps=steps, plane=plane, bath_K=bath_K, capacity_J_m3K=capacity_J_m3K,
                  direct_final_W=reference["history"][-1]["extra_W"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--intervals", type=int)
    parser.add_argument("--compare-mass", action="store_true")
    parser.add_argument("--plane", type=int, default=4)
    parser.add_argument("--steps", type=int, nargs="+", default=[2, 4, 8])
    parser.add_argument("--bath-K", type=float, default=299.98)
    parser.add_argument("--duration-s", type=float, default=.02)
    args = parser.parse_args()
    source = study("P1", 4, 8, 1, 4, trilinear=True, include_temperature=True,
                   heater_W=1.e-5, initial_delta_K=np.full(41*9*9, .1))
    for steps in args.steps:
        result = switch(source, args.plane, args.bath_K, args.duration_s, steps,
                        intervals=args.intervals, compare_mass=args.compare_mass)
        print(json.dumps(result, allow_nan=False), flush=True)
