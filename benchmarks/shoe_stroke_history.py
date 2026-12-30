"""Prescribed reversing strokes with pressure histories from a heated normal stop."""
import argparse
import json

import numpy as np

from scipy.optimize import brentq

from os_physics import solid
from .shoe_branches import model
from .shoe_face_rates import integrate
from .shoe_heater import load
from .shoe_tolerance import hot_time
from .shoe_tree import FAILURES


def history(signed_Pa, areas_m2, positions_m, times_s, *, mu=.2, kt_Pa_m=1e12, deposit=None,
            drive_N_m=None, initial=None, save=False):
    """Exact collinear return on each affine path, optionally continuing a saved state."""
    p, area, x, t = [np.asarray(a, float) for a in
                     (signed_Pa, areas_m2, positions_m, times_s)]
    if (t.ndim != 1 or area.ndim != 1 or len(t) < 2 or not len(area)
            or p.shape != (len(t), len(area)) or x.shape != t.shape
            or not all(np.isfinite(v).all() for v in (p, area, x, t))
            or min(area) <= 0 or min(np.diff(t)) <= 0
            or not 0 < mu < np.inf or not 0 < kt_Pa_m < np.inf):
        raise ValueError("need ordered times, strokes, pressures and positive areas and properties")
    if drive_N_m is not None and not 0 < drive_N_m < np.inf:
        raise ValueError("positive finite drive stiffness required")
    if initial is None:
        shear, slip, energy = np.zeros((3, len(area)))
    else:
        shear, slip, energy = [np.array(initial[k], float) for k in
                               ("shear_Pa", "slip_m", "dissipated_J_m2")]
        if (any(a.shape != area.shape or not np.isfinite(a).all() for a in (shear, slip, energy))
                or np.any(abs(shear) > mu*np.maximum(0., p[0]))
                or np.any(slip < 0.) or np.any(energy < 0.)):
            raise ValueError("invalid shear, absolute slip or loss for starting pressure")
    position = x[0] if drive_N_m is None else x[0]-area@shear/drive_N_m
    rows = []
    for i, (dx, dt) in enumerate(zip(np.diff(x), np.diff(t))):
        a, b = p[i:i+2]
        # Ignore the open portion of a crossing step. Newly engaged
        # springs start relaxed, and springs leaving unload to zero.
        p0, p1 = np.maximum(0., a), np.maximum(0., b)
        active = np.divide(p0+p1, abs(a)+abs(b), out=np.zeros_like(a),
                           where=(p0+p1) > 0)
        start, end = mu*p0, mu*p1
        if drive_N_m is not None:
            # Solve for spring force, bounded by the integrated Coulomb cap.
            # The residual strictly increases even on a fully sliding face.
            def balance(force):
                step = (x[i+1]-position)-force/drive_N_m
                return force-area@np.clip(shear+kt_Pa_m*step*active, -end, end)

            cap = area@end
            force = brentq(balance, -cap, cap, xtol=1e-30) if cap else 0.
            dx = (x[i+1]-position)-force/drive_N_m
            position = x[i+1]-force/drive_N_m
        trial = shear + kt_Pa_m*dx*active
        updated = np.clip(trial, -end, end)
        excess = trial-updated
        margin = np.maximum(0., start-np.sign(excess)*shear)
        sliding = np.divide(abs(excess), margin+abs(excess), out=np.zeros_like(a),
                            where=excess != 0)
        # Slip starts at normalized time 1-sliding within the contact.
        onset = end+sliding*(start-end)
        peak = np.where(excess != 0, np.sign(excess)*onset, updated)
        work = dx*area@(active*((1-sliding)*(shear+peak)+sliding*(peak+updated)))/2
        loss = area@(abs(excess)*(onset+end))/(2*kt_Pa_m)
        stored = area@(updated**2)/(2*kt_Pa_m)
        change = stored-area@(shear**2)/(2*kt_Pa_m)
        rows.append(dict(end_s=float(t[i+1]), work_J=float(work), dissipated_J=float(loss),
                         stored_J=float(stored), residual_J=float(work-loss-change),
                         reaction_N=float(-area@updated),
                         sliding_m2_s=float(dt*area@(active*sliding))))
        if drive_N_m is not None:
            rows[-1].update(command_m=float(x[i+1]), position_m=float(position),
                            spring_J=float(force**2/(2*drive_N_m)),
                            force_residual_N=float(force-area@updated))
        if deposit is not None:
            rows[-1]["nodal_J"] = deposit(area*abs(excess)*(onset+end)/(2*kt_Pa_m)).tolist()
        if save:
            slip += abs(excess)/kt_Pa_m
            energy += abs(excess)*(onset+end)/(2*kt_Pa_m)
        shear = updated
    state = {}
    if save:
        state["final"] = dict(shear_Pa=shear.tolist(), slip_m=slip.tolist(),
                              dissipated_J_m2=energy.tolist())
    return dict(**state, steps=rows, dissipated_J=sum(r["dissipated_J"] for r in rows),
                sliding_m2_s=sum(r["sliding_m2_s"] for r in rows),
                max_abs_residual_J=max(abs(r["residual_J"]) for r in rows))


def weights(level):
    if type(level) is not int or level < 0:
        raise ValueError("nonnegative integer levels required")
    points = np.eye(3)[None]
    for _ in range(level):
        a, b, c = points.transpose(1, 0, 2)
        u, v, w = (a+b)/2, (b+c)/2, (c+a)/2
        points = np.concatenate([np.stack(tri, axis=1) for tri in
                                 ((a, u, w), (u, b, v), (w, v, c), (u, v, w))])
    return points.mean(axis=1)


def centroids(xyz, faces, p, level):
    """Use the same material quadrature points at every time."""
    a, b, c = xyz[faces].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    points = weights(level)
    values = p[:, faces]@points.T
    return values.reshape(len(p), -1), np.repeat(area/len(points), len(points))


def projection(nodes, faces, level):
    """Transpose of P1 interpolation, acting on integrated sample losses."""
    shape = weights(level)

    def deposit(loss):
        local = loss.reshape(len(faces), len(shape))@shape
        return np.bincount(faces.ravel(), weights=local.ravel(), minlength=nodes)

    return deposit


def compare(divisions=2, fraction=.5, levels=(0, 2, 4), samples=(1, 2, 4),
            travel_m=3e-7, capacity=1e6, method="DOP853", nodal=False):
    """Refine pressure sampling in time independently of face quadrature."""
    if (not samples or any(type(n) is not int or n < 1 for n in samples)
            or method not in ("DOP853", "Radau") or not 0 < travel_m < np.inf):
        raise ValueError("positive sample counts, travel and supported integrator required")
    structure = model(1, 0., divisions=divisions)["structure"]
    stop, = structure["stops"]
    xyz = np.array(structure["nodes_m"])
    faces = np.array(stop["faces"])
    settings = dict(divisions=divisions, consistent_fraction=fraction,
                    volumetric_J_m3K=capacity, method=method, rtol=1e-9)
    holds, dense, trials = [], [], []
    result = dict(holds=holds, trials=trials)
    duration = .00125
    try:
        prep, = integrate(np.full(len(xyz), 300.), heater_W=load(divisions, 2.5),
                          baths_K=(320.,), hold_s=5., **settings)
        result["preparation"] = prep
        integrate(prep["end_K"], baths_K=(290., 325.)*2+(290.,), hold_s=duration,
                  max_step_s=duration/8, observe=dense.append, completed=holds.append, **settings)
    except FAILURES as exc:
        result["unresolved"] = str(exc)
    for h, sol in zip(holds, dense):
        try:
            h["hot"] = hot_time(sol, 7 if method == "DOP853" else 3, 20)
        except FAILURES as exc:
            h["hot_unresolved"] = str(exc)
    if "unresolved" in result:
        return result

    cache = {}

    def pressure(hold, fraction):
        key = (hold, fraction)
        if key not in cache:
            rise = dense[hold](duration*fraction)[:-1]
            fields = solid.solve(**structure, delta_K=rise)
            ux = np.array(fields["displacement_m"])[:, 0]
            cache[key] = stop["stiffness_N_m3"]*(ux-stop["gap_m"])
        return cache[key]

    for n in samples:
        trial = dict(samples_per_hold=n, rules=[])
        trials.append(trial)
        try:
            p = np.array([pressure(0, 0.)]+[pressure(i, j/n) for i in range(len(holds))
                                            for j in range(1, n+1)])
        except FAILURES as exc:
            trial["unresolved"] = str(exc)
            continue
        u = np.arange(len(p))/n
        x = travel_m*(1-abs(u%2-1))
        for level in levels:
            rule = dict(level=level)
            trial["rules"].append(rule)
            try:
                sampled, area = centroids(xyz, faces, p, level)
                deposit = projection(len(xyz), faces, level) if nodal else None
                rule.update(history(sampled, area, x, duration*u, deposit=deposit))
            except FAILURES as exc:
                rule["unresolved"] = str(exc)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, default=2)
    p.add_argument("--fraction", type=float, default=.5)
    p.add_argument("--levels", type=int, nargs="+", default=[0, 2, 4])
    p.add_argument("--samples", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--travel-m", type=float, default=3e-7)
    p.add_argument("--capacity", type=float, default=1e6)
    p.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    args = vars(p.parse_args())
    print(json.dumps(dict(settings=args, **compare(**args)), allow_nan=False))
