"""Continuous ramp versus saved chords at fixed mechanical and spatial quadrature."""
import argparse
import json
from math import fsum, pi

import numpy as np

from benchmarks.stop_footprint import geometry
from benchmarks.stop_gradient import replay
from benchmarks.stop_ramp import slab
from benchmarks.stop_volume import projection, rule
from os_physics import solid, _stops


def temperature_error(times, samples, modes):
    """Pointwise chord error in K on each interval, including odd-mode tails."""
    # Sum of n^-3 beyond 2*modes <= integral from 2*modes to infinity.
    tail = 80/(pi**3*(2*modes)**2)*np.exp(-pi**2*(2*modes+1)**2*times/40)
    tail[0] = 0.  # slab sets the initial condition exactly
    end = np.maximum(tail[:-1:2], tail[2::2])[:, None]
    mid = tail[1::2, None]
    defect = (samples[:-1:2]+samples[2::2])/2-samples[1::2]
    # Exact chord minus convex temperature is concave with zero endpoints.
    # Its maximum is at most twice its value at the midpoint.
    return 2*np.maximum(0., defect+end+mid)+end


def sensitivity(s):
    """Detached projections in metres per unit cell-average axial strain."""
    x = np.asarray(s["nodes_m"])
    cells = np.asarray(s["tetrahedra"])
    material = dict(s["materials"][0])
    alpha, law = solid._expansion(material)
    if np.any(alpha[1:]) or np.any(law[0][1:]):
        raise ValueError("expected axial expansion only")
    fixed = s["fixed"]+list(dict(s["prescribed_m"]))
    _, k, f, free, _, _ = solid._assemble(
        x, cells, [material], s["material_ids"], fixed, s["frame"])
    stop, = s["stops"]
    b, area, _, _ = _stops._samples([stop], x, cells, None, len(f))
    adjoint = np.zeros((len(area), len(f)))
    adjoint[:, free] = np.linalg.solve(k[free][:, free].toarray().T,
                                       b[:, free].toarray().T).T
    columns = []
    for ids in cells:
        volume, strain, elastic, _, _ = solid._element(x[ids], **material)
        dofs = (3*ids[:, None]+np.arange(3)).ravel()
        columns.append(adjoint[:, dofs] @ (volume*strain.T @ elastic[:, 0]))
    slope, lo, hi = law
    tangent = max(abs(alpha[0]+slope[0]*t) for t in (lo, hi))
    return np.column_stack(columns), tangent, area*stop["stiffness_N_m3"]


def local_ranges(intervals, gap_m):
    """First exclude unloaded times, then integrate the remaining force errors."""
    for row in intervals:
        peak = row["detached_peak"]["critical_gap_m"]
        radius = row["free_error_m"]
        low, high = peak-radius, peak+radius
        row["continuous_critical_gap_m"] = [low, high]
        if high <= gap_m:
            # Zero force is feasible for the entire interval. Uniqueness
            # follows from positive spring stiffness and PSD compliance.
            row["contact"] = "unloaded"
            row["continuous_impulse_N_s"] = [0., 0.]
            continue
        row["contact"] = "engages" if low > gap_m else "unresolved"
        change = (row["end_s"]-row["start_s"])*row["force_error_N"]
        a, b = row["unresolved_impulse_range_N_s"]
        known = row["covered_impulse_N_s"]
        row["continuous_impulse_N_s"] = [max(0., known+a-change), known+b+change]
    peak = [max(r["continuous_critical_gap_m"][i] for r in intervals) for i in (0, 1)]
    impulse = [fsum(r["continuous_impulse_N_s"][i] for r in intervals) for i in (0, 1)]
    return dict(continuous_critical_gap_m=peak, continuous_impulse_N_s=impulse)


def study(axial=2, steps=16, order=8, modes=128, gap_m=440e-9, tolerance_s=1e-6):
    if any(type(n) is not int or n < 1 for n in (axial, steps)):
        raise ValueError("positive mesh and time counts required")
    s = geometry(1, 1, 0, axial)
    s["stops"][0]["gap_m"] = gap_m
    x, force = projection(s, order)
    nodes = np.asarray(s["nodes_m"])
    _, w = rule(nodes[np.asarray(s["tetrahedra"]), 0], order)
    times = np.linspace(0., 10., 2*steps+1)
    values = slab(x, times, modes)
    row = replay(s, times[::2], values[::2], tolerance_s, thermal_force=force)
    error = temperature_error(times, values, modes).reshape(steps, len(w), order)
    response, tangent, stiffness = sensitivity(s)
    displacement = tangent*((error*w).sum(axis=2) @ abs(response).T)
    # Unit Lipschitz in sqrt(stiffness)-scaled coordinates, including switches.
    load = np.sqrt(stiffness.sum()*(displacement**2 @ stiffness))
    for interval, e, d, p in zip(row["intervals"], error, displacement, load):
        interval.update(temperature_error_K=float(e.max()),
                        free_error_m=float(d.max()), force_error_N=float(p))
    impulse = fsum(load*np.diff(times[::2]))
    low, high = row["impulse_range_N_s"]
    peak = row["detached_maxima"][0]["critical_gap_m"]
    radius = float(displacement.max())
    return dict(order=order, modes=modes, tolerance_s=tolerance_s, chord=row,
                local=local_ranges(row["intervals"], gap_m),
                impulse_error_N_s=impulse,
                continuous_impulse_N_s=[max(0., low-impulse), high+impulse],
                continuous_critical_gap_m=[peak-radius, peak+radius])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int, default=16)
    parser.add_argument("--axial", type=int, default=2)
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--modes", type=int, default=128)
    parser.add_argument("--gap-nm", type=float, default=440.)
    args = parser.parse_args()
    print(json.dumps(study(args.axial, args.steps, args.order, args.modes,
                           args.gap_nm*1e-9), allow_nan=False))
