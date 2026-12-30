"""Minimum Euclidean centroid shift for a common footprint to mask the eighth-pulse error."""
import argparse
import json

import numpy as np
from scipy.optimize import linprog

from os_physics.mesh import solve as mesh
from os_physics.project import run
from .base_probe_wave_drag import LIMIT, POINT, SIZE, modes, request
from .base_probe_wave_locus import minimum, polygons


def shift(offsets, values, cap, margin, tolerance, limit):
    """Offsets in mm and vector errors in nm. Keep gate tail uncertainty explicit."""
    floor, initial, seed, _ = minimum(values, .0001, limit)
    if floor > cap+margin:
        return dict(status="excluded", peak_lower_nm=float(floor-margin))
    if initial > cap-margin:
        return dict(status="unresolved", peak_lower_nm=float(max(0., floor-margin)))
    w = seed.copy()
    directions = [offsets[:, 0], -offsets[:, 0], offsets[:, 1], -offsets[:, 1]]
    supports = []
    lower = 0.
    upper = np.inf
    for step in range(limit):
        centre = w @ offsets
        norm = np.linalg.norm(centre)
        if norm > 0:
            directions.append(offsets @ (centre/norm))
        error = np.einsum("v,vgi->gi", w, values)
        norms = np.linalg.norm(error, axis=1)
        peak = norms.max()
        if peak > 0:
            j = norms.argmax()
            supports.append(values[:, j] @ (error[j]/peak)-(cap+margin))
        candidate = w
        if peak > cap-margin:
            # Interpolate back to the known feasible footprint. Convexity
            # controls the maximum over all gates after this repair.
            mix = (peak-(cap-margin))/(peak-initial)
            candidate = (1-mix)*w+mix*seed
        size = np.linalg.norm(candidate @ offsets)
        if size < upper:
            upper, witness = size, candidate.copy()
        if upper-lower <= tolerance:
            break
        rows = np.array(directions+supports)
        penalties = np.r_[-np.ones(len(directions)), np.zeros(len(supports))]
        result = linprog(np.r_[np.zeros(len(w)), 1.], np.column_stack((rows, penalties)),
                         np.zeros(len(rows)), np.r_[np.ones(len(w)), 0.][None], [1.],
                         bounds=[(0., None)]*len(w)+[(None, None)], method="highs",
                         options={"primal_feasibility_tolerance": 1e-9,
                                  "dual_feasibility_tolerance": 1e-9})
        if not result.success:
            break
        w = np.maximum(0., result.x[:-1])
        w /= w.sum()
        dual = np.maximum(0., -result.ineqlin.marginals)
        scale = dual[:len(directions)].sum()
        if scale > 0:
            lower = max(lower, np.min((dual/scale) @ rows))
    actual = np.einsum("v,vgi->gi", witness, values)
    return dict(status="resolved" if upper-lower <= tolerance else "unresolved",
                iterations=step+1, shift_mm=[float(lower), float(upper)],
                witness_offsets_mm=offsets[witness > 0].tolist(), weights=witness[witness > 0].tolist(),
                centroid_offset_mm=(witness @ offsets).tolist(),
                peak_upper_nm=float(np.linalg.norm(actual, axis=1).max()+margin))


def replay(n, k, mirror, result):
    data = request(n, k)
    grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
    data["structure"]["tetrahedra"] = grid["tetrahedra"]
    points = np.array(POINT[1:])+np.asarray(result["witness_offsets_mm"])*.001
    data["relative_probes"] = {
        f"{j}{a}": dict(probe, point_m=[POINT[0], *coords])
        for j, coords in enumerate(points.tolist()) for a, probe in data["relative_probes"].items()}
    outputs = run(data, "base_history")["relative_probes"]
    reference, tail = modes()
    low, high = np.zeros_like(reference), np.zeros_like(reference)
    for j, weight in enumerate(result["weights"]):
        for i, axis in enumerate("xyz"):
            readings = np.array([p["predicted_m"] for p in outputs[f"{j}{axis}"]["candidates"]])
            if not len(readings):
                raise ArithmeticError("uncovered witness")
            low[:, i] += weight*readings.min(axis=0)
            high[:, i] += weight*readings.max(axis=0)
    worst = np.maximum(abs(low-reference), abs(high-reference))+tail
    return dict(replay_upper_nm=float(np.linalg.norm(worst, axis=1).max()*1e9),
                projection_spread_nm=float((high-low).max()*1e9))


def study(n=26, k=2, mirror="", tolerance_mm=.001, limit=100, check=False):
    if not 0 < tolerance_mm < np.inf or type(limit) is not int or limit < 1:
        raise ValueError("positive tolerance and integer budget required")
    pieces, margin = polygons(n, k, mirror, 24., 4.)
    points, values = [np.concatenate(x) for x in zip(*pieces, strict=True)]
    result = shift((points-POINT[1:])*1000, values, LIMIT*1e9, margin, tolerance_mm, limit)
    if check and "weights" in result:
        result.update(replay(n, k, mirror, result))
    return dict(cells=[n, k, k], mirror_axes=mirror, tolerance_mm=tolerance_mm,
                modal_margin_nm=float(margin), **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--n", type=int, default=26)
    parser.add_argument("--k", type=int, default=2)
    parser.add_argument("--mirror", default="")
    parser.add_argument("--tolerance-mm", type=float, default=.001)
    parser.add_argument("--limit", type=int, default=100)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
