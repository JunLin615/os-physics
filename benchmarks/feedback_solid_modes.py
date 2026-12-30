"""Thermal growth with instantaneous elastic motion of the illuminated prism."""
import argparse
import json

import numpy as np
from scipy.linalg import eigvals
from scipy.sparse.linalg import splu

from os_physics import solid, transfer
from .feedback_solid import absorb, illuminate
from .feedback_solid_branches import setup
from .feedback_solid_follow import follow


def compliance(body, free):
    """Static displacement per free nodal kelvin, P1 prism with a fixed back."""
    materials = [dict(m) for m in body["materials"]]
    strain, law = solid._expansion(materials[0])
    if law is not None or len(materials) != 1:
        raise ValueError("one constant prism material required")
    x, K, _, dofs, records, _ = solid._assemble(**dict(body, materials=materials))
    force = np.zeros((3*len(x), len(x)))
    for cell, (rows, B, D, _, volume) in zip(body["tetrahedra"], records, strict=True):
        # Equal weights for the four nodal temperatures in the cell mean.
        force[np.ix_(rows, cell)] += (volume/4*B.T @ D @ strain)[:, None]
    motion = np.zeros((3*len(x), len(free)))
    motion[dofs] = splu(K[dofs][:, dofs].tocsc()).solve(force[np.ix_(dofs, free)])
    return motion.reshape(len(x), 3, len(free))


def model(row):
    u = np.array(row["displacement_m"])
    case, _, _, _, _, _, _, H, C, free = setup(row["n"], row["depth"], row["order"], u)
    body = case["structure"]
    R = compliance(body, free)
    T = np.array(row["temperature_K"])
    d = T[free]-300.
    samples = []

    def heat(delta):
        temp = T.copy()
        temp[free] = 300.+delta
        info, points, weights, angles, readings = illuminate(
            case, R @ delta, temp, row["incident_W"], order=row["order"])
        if not points:
            raise ValueError("beam missed")
        ids, b, report = transfer._project(points, body["nodes_m"], case["triangles"], 1e-9)
        if report["uncovered_indices"]:
            raise ValueError("uncovered sample")
        power = absorb(weights, angles, readings)
        load = np.zeros(len(T))
        np.add.at(load, ids, power[:, None]*b)
        samples.append(info["rays"])
        return load[free]

    return d, H, C, heat, samples, float(abs(u-R @ d).max())


def growth(row, steps=(.001, .0001)):
    if "unresolved" in row:
        return dict(unresolved=row["unresolved"])
    d, H, C, heat, samples, error = model(row)
    result = dict(displacement_error_m=error, rates=[],
                  residual_W=float(abs(heat(d)-H @ d).max()))
    for step in steps:
        if not 0 < step < np.inf:
            raise ValueError("positive temperature increment required")
        before = len(samples)
        gradient = np.column_stack([(heat(d+e)-heat(d-e))/(2*step)
                                    for e in step*np.eye(len(d))])
        # Moving projection breaks the symmetry of B.T diag(dQ/dT) B.
        rates = eigvals(gradient-H, C)
        leading = rates[np.argmax(rates.real)]
        result["rates"].append(dict(step_K=step, real_per_s=float(leading.real),
                                    imag_per_s=float(leading.imag),
                                    ray_counts=sorted(set(samples[before:]))))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--watts", type=float, default=4.)
    p.add_argument("--seeds", type=float, nargs="+", default=[301., 307., 311., 313.])
    args = vars(p.parse_args())
    for seed in args.pop("seeds"):
        row = follow(**args, seed=seed)
        try:
            row["moving"] = growth(row)
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["moving"] = dict(unresolved=str(exc))
        print(json.dumps(row, allow_nan=False), flush=True)
