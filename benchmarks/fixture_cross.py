"""Cross in-plane and thickness refinement on one frozen fixture solution."""
import argparse
import json

import numpy as np

from os_physics.mesh import solve as mesh
from .fixture_feedback import study as feedback
from .fixture_local import _edges, _sample, stress_path
from .fixture_sampling import prolong
from .fixture_transfer import GAP, SIZE, _mechanical, basis


PATH = (.018, .00271, .00041, .020, .00295, .00059)
KEYS = ("delta_K", "displacement_m", "stress_Pa")


def _contrast(rows, weights, signs):
    """Length-normalized L2 differences, retaining vector/tensor correlations."""
    result = {"tilt_nrad": sum(s*r["tilt_nrad"] for s, r in zip(signs, rows))}
    for key in KEYS:
        values = sum(s*np.array([p[key] for p in r["samples"]]) for s, r in zip(signs, rows))
        squared = (values.reshape(len(weights), -1)**2).sum(axis=1)
        result["rms_"+key] = float(np.sqrt(weights @ squared))
    return result


def crossed(source, plane=1, layers=2, path_m=PATH, *, held=False):
    """Compare four mechanical solves. The source field stays unchanged."""
    if any(type(n) is not int or n < 1 for n in (plane, layers)) or type(held) is not bool:
        raise ValueError("expected positive counts and a boolean held flag")
    result = dict(source=source, held=held, rows=[])
    if "unresolved" in source:
        result["unresolved"] = source["unresolved"]
        return result
    if source["method"] != "P1":
        raise ValueError("expected a P1 thermal source")
    thermal = source["thermal"]
    temp = np.asarray(source["thermal_delta_K"])
    coarse = (10*plane, 2*plane, layers)

    def sample(counts):
        return basis(mesh(counts, SIZE, "bench")["nodes_m"], thermal, "P1") @ temp

    base = sample(coarse)
    fields = []
    cuts = [0.]
    rows = result["rows"]
    for label, p, n in (("base", plane, layers), ("plane", 2*plane, layers),
                        ("thickness", plane, 2*layers), ("both", 2*plane, 2*layers)):
        counts = (10*p, 2*p, n)
        row = dict(case=label, mechanical=counts)
        rows.append(row)
        try:
            field = prolong(coarse, base, counts) if held else sample(counts)
            motion = dict(trilinear=True)
            settings = dict(plane=p, layers=n, gap_nm=GAP)
            row["tilt_nrad"] = _mechanical("P1", field, settings, source["depth"],
                                           trace=motion, trilinear=True)
            path = stress_path(path_m, "P1", counts, field, motion)
            row["path"] = path
            if "unresolved" in path:
                row["unresolved"] = path["unresolved"]
                continue
            cuts.extend(part["end_fraction"] for part in path["segments"])
            motion["edge_map"] = _edges(motion)
            fields.append((row, field, motion))
        except (ArithmeticError, RuntimeError, ValueError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
    if not fields:
        result["unresolved"] = "no complete path"
        return result

    # Split at every displacement-gradient jump. Within a piece Q1 temperature
    # has degree <= 3, stress <= 6, squared stress differences <= 12.
    cuts = np.unique(cuts)
    x, w = np.polynomial.legendre.leggauss(7)
    t = (cuts[:-1, None]+np.diff(cuts)[:, None]*(x+1)/2).ravel()
    weights = np.outer(np.diff(cuts), w/2).ravel()
    a, b = np.asarray(path_m).reshape(2, 3)
    points = a+t[:, None]*(b-a)
    result.update(points_m=points.tolist(), normalized_weights=weights.tolist(),
                  source_delta_K=(basis(points, thermal, "P1") @ temp).tolist())
    for row, field, motion in fields:
        try:
            row["samples"] = [_sample(q, row["mechanical"], "P1", field, motion) for q in points]
        except ValueError as exc:
            row["unresolved"] = str(exc)
    if any("unresolved" in row for row in rows):
        result["unresolved"] = "incomplete crossing"
        return result
    result["contrasts"] = {
        key: _contrast(rows, weights, signs)
        for key, signs in dict(plane=(-1, 1, 0, 0), thickness=(-1, 0, 1, 0),
                               plane_at_fine_z=(0, 0, -1, 1), thickness_at_fine_xy=(0, -1, 0, 1),
                               interaction=(1, -1, -1, 1)).items()}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--held", action="store_true")
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--layers", type=int, default=2)
    args = parser.parse_args()
    source = feedback("P1", 2, 4, 2, 4, trilinear=True, include_temperature=True, path_m=PATH)
    print(json.dumps(crossed(source, **vars(args)), allow_nan=False))
