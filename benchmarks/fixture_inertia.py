"""Inertial lag under sampled equilibrium motion of a synthetic thermal fixture."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_feedback import study
from .fixture_live import transient
from .fixture_transfer import case, GAP, SLOPE, reverse_layers
from .fixture_trilinear import solve


def follow(K, M, targets, duration, subdivisions):
    """Undamped average acceleration, from rest, piecewise affine target."""
    if (len(targets) < 2 or not 0 < duration < np.inf
            or type(subdivisions) is not int or subdivisions < 1):
        raise ValueError("positive duration, substeps and two or more samples required")
    dt = duration/((len(targets)-1)*subdivisions)
    factor = splu((M+(.5*dt)**2*K).tocsc())
    u = np.zeros_like(targets[0], dtype=float)
    v, a = u.copy(), u.copy()
    yield u
    for start, end in zip(targets, targets[1:]):
        for i in range(1, subdivisions+1):
            target = start+(end-start)*(i/subdivisions)
            trial = u+dt*v+(.5*dt)**2*a
            new = factor.solve(K @ (target-trial))
            u = trial+(.5*dt)**2*new
            v += .5*dt*(a+new)
            a = new
            yield u


def check(run, mass, duration, steps, subdivisions, density=2700., *, direct=False):
    if not 0 < density < np.inf:
        raise ValueError("positive density required")
    fields = []
    data = transient(run, steps, duration, mass=mass, frozen=True, exponential=True, snapshots=fields)
    if "unresolved" in data:
        return data
    counts = run["mechanical"]
    spec = case(plane=counts[0]//10, layers=counts[2], gap_nm=GAP)
    body = spec["structure"]
    if run["reverse_z"]:
        ids = reverse_layers(counts)
        body["tetrahedra"] = ids[body["tetrahedra"]][:, [1, 0, 2, 3]].tolist()
    body["stops"][-1]["subdivisions"] = run["depth"]
    body["materials"][0]["stiffness_law"]["slope_per_K"] = SLOPE
    state = {}
    options = dict(cut_order=run.get("cut_order"), tolerance_N=run.get("tolerance_N", 1.e-11))
    solve(body, fields[0], counts, linearization=state, **options)
    free, initial = state["free"], state["initial"]
    K = state["stiffness"][free][:, free]
    M = density*state["volume"][free][:, free]
    i, j = spec["metadata"]["probes"]
    def tilt(u):
        return (u[3*i+2]-u[3*j+2])*1e9/.008
    def changes(u):
        active = state["bilateral"] | (state["B"] @ u > state["gaps"])
        return int(np.count_nonzero(active != state["active"]))
    frames = []
    targets = [np.zeros(len(free))]
    changed = [0]
    angles = [tilt(initial)]
    for field in fields[1:]:
        frame = {} if direct else None
        result = solve(body, field, counts, linearization=frame, **options)
        if direct:
            frames.append({key: frame[key] for key in ("bulk", "force")})
        u = np.vstack((result["displacement_m"], result["mid_displacement_m"])).ravel()
        targets.append((u-initial)[free])
        angles.append(tilt(u))
        changed.append(changes(u))
    if max(abs(np.subtract(angles, [r["tilt_nrad"] for r in data["history"]]))) > 1e-6:
        raise ArithmeticError("static probes disagree")
    out = dict(reverse_z=run["reverse_z"], mass=mass, density_kg_m3=density,
               duration_s=duration, steps=steps, static_mean_nrad=data["mean_nrad"],
               static_changed=max(changed), initial_nrad=angles[0], refinements=[])
    for n in subdivisions:
        trace, switches = [], []
        for delta in follow(K, M, targets, duration, n):
            u = initial.copy()
            u[free] += delta
            trace.append(tilt(u))
            switches.append(changes(u))
        mean = sum(a+b for a, b in zip(trace, trace[1:]))/(2*(len(trace)-1))
        out["refinements"].append(dict(substeps=n, mean_nrad=mean, final_nrad=trace[-1],
                                        changed=max(switches), unresolved=bool(max(switches+changed))))
        if direct:
            from .fixture_dynamic import history
            samples = [angles[0]]
            records = []
            row = out["refinements"][-1]
            try:
                for u, item in history(state, frames, density, duration, n):
                    samples.append(tilt(u))
                    records.append(item)
                row["dynamic"] = dict(mean_nrad=sum(a+b for a, b in zip(samples, samples[1:]))
                                      /(2*len(records)), final_nrad=samples[-1], history=records)
            except ArithmeticError as exc:
                row["dynamic"] = dict(unresolved=str(exc), history=records)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, default=4)
    p.add_argument("--substeps", type=int, nargs="+", default=[4, 8, 16])
    p.add_argument("--duration", type=float, default=6e-6)
    p.add_argument("--density", type=float, default=2700.)
    p.add_argument("--direct", action="store_true")
    args = p.parse_args()
    for reverse in (False, True):
        run = study("P1", 4, 8, 1, 4, trilinear=True, include_temperature=True,
                    reverse_z=reverse, heater_W=1e-5, initial_delta_K=np.full(41*9*9, .1))
        for mass in ("lumped", "consistent"):
            print(json.dumps(check(run, mass, args.duration, args.steps, args.substeps,
                                   args.density, direct=args.direct), allow_nan=False), flush=True)
