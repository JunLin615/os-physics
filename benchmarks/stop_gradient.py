"""Synthetic transient conduction and contact with sample-dependent reversal times."""
import argparse
import json
from math import fsum

import numpy as np

from benchmarks.stop_hidden import setup
from benchmarks.stop_footprint import traction
from os_physics import solve, solid, _stops
from os_physics._crossings import _peak


def impulse_range(data, stiffness, dt, center_force=None):
    """Positive spring law with symmetric PSD compliance, ignoring roundoff."""
    norm = np.sqrt(stiffness.sum())
    if center_force is None:
        upper = norm*np.linalg.norm(np.sqrt(stiffness)*np.maximum(data.max(axis=1), 0))
        return [0., float(dt*upper)]
    # Strong monotonicity in scaled force coordinates gives a unit Lipschitz
    # constant. The quadratic curve stays in the hull of its controls.
    center = data @ [.25, .5, .25]
    delta = np.sqrt(stiffness[:, None])*(data-center[:, None])
    radius = norm*np.linalg.norm(delta, axis=0).max()
    return [float(dt*max(0., center_force-radius)), float(dt*(center_force+radius))]


def partition(control, influence, stiffness, duration_s, tolerance_s):
    """Subdivide detached quadratic Bezier controls in metres, checking each spring."""
    if not 0 < tolerance_s <= duration_s < np.inf:
        raise ValueError("require positive tolerance within interval")
    identity = np.eye(len(stiffness))
    stack = [(0., duration_s, control)]
    pieces, pending = [], []
    while stack:
        lo, hi, data = stack.pop()
        # A fixed active set acts on all three coefficients by the same map.
        # If all controls have the required sign, so does the whole curve.
        mask = np.zeros(len(stiffness), bool)
        seen = set()
        while mask.tobytes() not in seen:
            seen.add(mask.tobytes())
            excess = np.linalg.solve(identity+influence*(mask*stiffness), data)
            updated = excess @ [1., 2., 1.] > 0
            if np.array_equal(updated, mask):
                break
            mask = updated
        else:
            pending.append(dict(offset_s=[lo, hi], reason="active set cycle",
                                impulse_range_N_s=impulse_range(data, stiffness, hi-lo)))
            continue
        uncertain = np.flatnonzero(np.any(np.where(mask[:, None], excess < 0, excess > 0), axis=1))
        if not len(uncertain):
            force = (mask*stiffness) @ excess
            pieces.append(dict(offset_s=[lo, hi], active=np.flatnonzero(mask).tolist(),
                               impulse_N_s=(hi-lo)*float(force.mean())))
            continue
        mid = lo+(hi-lo)/2
        if hi-lo <= tolerance_s or not lo < mid < hi:
            force = (mask*stiffness) @ excess @ [.25, .5, .25]
            pending.append(dict(offset_s=[lo, hi], reason="sign", samples=uncertain.tolist(),
                                impulse_range_N_s=impulse_range(data, stiffness, hi-lo, force)))
            continue
        a, b, c = data.T
        left, right = (a+b)/2, (b+c)/2
        center = (left+right)/2
        stack.append((mid, hi, np.column_stack((center, right, c))))
        stack.append((lo, mid, np.column_stack((a, left, center))))
    unresolved_range = [fsum(r["impulse_range_N_s"][i] for r in pending) for i in (0, 1)]
    return dict(unresolved_impulse_range_N_s=unresolved_range, pieces=pieces, unresolved=pending,
                covered_impulse_N_s=fsum(r["impulse_N_s"] for r in pieces),
                unresolved_s=fsum(b-a for a, b in (r["offset_s"] for r in pending)))


def study(axial=2, steps=1, gap_m=430e-9, tolerance_s=1e-6):
    """Ramp both ends 1 K/s, distributed 0.5 N load, no thermal feedback."""
    model, _ = setup(1)
    model["parts"]["bar"]["shape"][0] = axial
    model["anchors"]["right"]["stop"]["gap_m"] = gap_m
    times = np.linspace(0., 10., steps+1)
    thermal = model["thermal"]
    del thermal["stop_crossings"]
    thermal.update(times_s=times.tolist(), snapshot_indices=[0, steps],
                   fixed_K={name: (300+times).tolist() for name in ("left", "right")})
    run = solve(model)
    s = run["case"]["structure"]
    temperatures = np.asarray(run["fields"]["history_K"])-300
    return replay(s, times, temperatures, tolerance_s)


def replay(s, times, temperatures, tolerance_s, *, thermal_force=None):
    """Use nodal rises or a thermal-only force callback on sampled rises."""
    x = np.asarray(s["nodes_m"])
    axial = len(np.unique(x[:, 0]))-1
    steps = len(times)-1
    stop, = s["stops"]
    gap_m = stop["gap_m"]
    loads = traction(x, stop["faces"], (1, 1), .5)
    material, = s["materials"]
    material = dict(material)
    law = solid._expansion(material)
    fixed = s["fixed"]+list(dict(s["prescribed_m"]))

    def assemble(delta):
        _, k, f, free, _, _ = solid._assemble(
            x, s["tetrahedra"], [material], s["material_ids"], fixed, s["frame"],
            loads_N=loads, delta_K=delta, alpha_laws=[law])
        return k, f, free

    if thermal_force is None:
        k, f, free = assemble(temperatures[0])

        def force(delta):
            return assemble(delta)[1]
    else:
        k, f, free = assemble(np.zeros(len(x)))

        def force(delta):
            return f + thermal_force(delta)

    b, area, _, _ = _stops._samples([stop], x, s["tetrahedra"], None, len(f))
    normal = b[:, free].toarray()
    projection = np.linalg.solve(k[free][:, free].toarray().T, normal.T).T
    rows, peaks = [], []
    for i, (start, end) in enumerate(zip(temperatures, temperatures[1:])):
        projected = np.array([projection @ force(t)[free]
                              for t in (start, (start+end)/2, end)])
        peak = _peak(*projected)
        a, m, c = projected-gap_m
        time = times[i]+peak["fraction"]*(times[i+1]-times[i])
        peaks.append(dict(interval=i, sample=int(peak["sample"]), time_s=float(time),
                          critical_gap_m=float(peak["excess_m"])))
        control = np.column_stack((a, 2*m-(a+c)/2, c))
        row = partition(control, projection @ normal.T, area*stop["stiffness_N_m3"],
                        float(times[i+1]-times[i]), tolerance_s)
        row.update(start_s=float(times[i]), end_s=float(times[i+1]),
                   detached_peak=peaks[-1],
                   end_rise_K=[float(end.min()), float(end.max())])
        rows.append(row)
    total = [fsum(r["covered_impulse_N_s"]+r["unresolved_impulse_range_N_s"][i]
                  for r in rows) for i in (0, 1)]
    maximum = max(p["critical_gap_m"] for p in peaks)
    return dict(impulse_range_N_s=total, axial=axial, steps=steps, gap_m=gap_m, intervals=rows,
                detached_maxima=[p for p in peaks if p["critical_gap_m"] == maximum],
                covered_impulse_N_s=fsum(r["covered_impulse_N_s"] for r in rows),
                unresolved_s=fsum(r["unresolved_s"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axial", type=int, default=2)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--gap-nm", type=float, default=430.)
    parser.add_argument("--tol", type=float, default=1e-6)
    args = parser.parse_args()
    print(json.dumps(study(args.axial, args.steps, args.gap_nm*1e-9, args.tol), allow_nan=False))
