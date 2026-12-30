"""Rebalance a P2 gauge at material points with moving incidence normals."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from os_physics.feedback import iterate
from .feedback_pupil import tangents
from .feedback_stack import power, setup


def local(case, state, angle):
    face, = case["triangles"]
    x = np.asarray(case["structure"]["nodes_m"])[face]
    edges = {tuple(sorted(pair)): u for pair, u in
             zip(state["mid_edges"], state["mid_displacement_m"], strict=True)}
    u = [state["displacement_m"][i] for i in face]
    u.extend(edges[tuple(sorted((a, b)))] for a, b in zip(face, face[1:]+face[:1]))
    jac, _ = tangents(x, np.array(u), np.zeros((6, 3)))
    normal = np.cross(jac[:2, 0], jac[:2, 1])
    # Inward normal for the gauge occupying z>=0.
    if not np.all(normal[:, 2] > 0):
        raise ValueError("folded illuminated face")
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    a = np.radians(angle)
    direction = np.array([np.sin(a), 0., np.cos(a)])
    cosine = normal @ direction
    if not np.all(cosine > 0):
        raise ValueError("back illumination")
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(normal, direction), axis=1), cosine))


def independent(angle, beam, law, alpha):
    def residual(d):
        # Compatible free displacement for a linear temperature field:
        # alpha*((d0+grad.dX)*X-grad*|X|^2/2) plus a z datum translation.
        tilt = np.degrees(np.arctan2(alpha*d[0], 1+alpha*d[1]))
        angles = [angle, abs(angle+tilt)]
        if max(angles) >= 90:
            raise ValueError("back illumination")
        q0, q1 = [power(dict(r, angle_deg=a), beam["stack"], t, law["dn_per_K"],
                        law["dk_per_K"])[2] for r, a, t in zip(beam["rays"], angles, d, strict=True)]
        return d-60*np.array([q0+q1, q0+2*q1])
    sol = root(residual, np.zeros(2), tol=1e-11)
    if not sol.success or max(abs(sol.fun)) > 1e-9:
        raise RuntimeError("unresolved free equilibrium")
    return sol.x+300


def compare(angle, optical, *, free=True, steps=6):
    case, beam, law = setup(angle, 2)
    if free:
        case["structure"]["midpoint_axes"] = []
    trace = []
    angles = np.full(2, angle, dtype=float)
    for _ in range(steps):
        for r, a in zip(beam["rays"], angles, strict=True):
            r["angle_deg"] = float(a)
        out = iterate(case, beam, optical, tolerance_K=1.e-8, **law)
        updated = local(case, out["assembly"]["structure"], angle)
        mismatch = float(max(abs(updated-angles)))
        temperature = out["surface"]["temperature_K"]
        trace.append(dict(angles_deg=angles.tolist(), mismatch_deg=mismatch,
                          temperature_K=temperature, thermal=out["trace"][-1]))
        if mismatch < 1.e-9:
            break
        angles = updated
    else:
        return dict(trace=trace, unresolved="angle iteration budget")
    result = dict(trace=trace, delta_K=(np.array(temperature)-trace[0]["temperature_K"]).tolist())
    if free:
        exact = independent(angle, beam, law, case["structure"]["materials"][0]["alpha_per_K"])
        result.update(independent_K=exact.tolist(), max_difference_K=float(max(abs(temperature-exact))))
    return result


if __name__ == "__main__":
    from os_photonics import solve
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles", type=float, nargs="+", default=[0., 45., 70.])
    args = parser.parse_args()
    for a in args.angles:
        for free in (True, False):
            try:
                row = compare(a, solve, free=free)
            except (ValueError, RuntimeError) as exc:
                row = dict(unresolved=str(exc))
            print(json.dumps(dict(angle_deg=a, free=free, **row), allow_nan=False), flush=True)
