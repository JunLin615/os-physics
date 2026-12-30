"""Synthetic four-point contrasts isolating mixed scattering on the used seventh pulse."""
import argparse
import json
from math import hypot, sqrt

import numpy as np

from os_physics.project import run
from .base_probe_arrival import request
from .base_probe_mesh import case

GATES = ((4640, 4670), (4690, 4710), (4715, 4735))
YS = (73, 64, 53)
ZS = (56, 51)


def onset(y, z):
    """Earliest possible influence of both lateral directions, coordinates in mm."""
    return .001*hypot(200, min(y, 100-y), min(z, 100-z))/sqrt(1920)


def inputs(n, transverse=2):
    data = request(n)
    grid = case([n, transverse, transverse], "")["structure"]
    for key in ("fixed", "nodes_m", "tetrahedra", "material_ids"):
        data["structure"][key] = grid[key]
    data["relative_probes"] = {
        f"{axis}_{y}_{z}": dict(spec, point_m=[.2, y/1000, z/1000],
                                windows_s=(np.array(GATES)*1e-6).tolist())
        for axis, spec in data["relative_probes"].items() for y in YS for z in ZS}
    return data


def study(n=12, transverse=2):
    data = inputs(n, transverse)
    active = onset(YS[0], ZS[0])
    other = min(onset(y, z) for y in YS for z in ZS if (y, z) != (YS[0], ZS[0]))
    if not GATES[-2][1]*1e-6 < active < GATES[-1][0]*1e-6 < GATES[-1][1]*1e-6 < other:
        raise ValueError("require causal controls followed by one isolated point")
    result = run(data, "base_history")
    rows = []
    for y in YS[1:]:
        points = [(YS[0], ZS[0]), (YS[0], ZS[1]), (y, ZS[0]), (y, ZS[1])]
        contrast = np.zeros((len(GATES), 2))
        weights = np.zeros(len(data["structure"]["nodes_m"]))
        for sign, (a, b) in zip((1, -1, -1, 1), points, strict=True):
            for i, axis in enumerate("xy"):
                candidate, = result["relative_probes"][f"{axis}_{a}_{b}"]["candidates"]
                if candidate["truncation"]["omitted_count"]:
                    raise ArithmeticError("full coordinates required")
                contrast[:, i] += sign*np.array(candidate["predicted_m"])
                if not i:
                    weights[candidate["vertices"]] += sign*np.array(candidate["weights"])
        rows.append(dict(y_mm=y, z_mm=ZS[1], contrast_m=contrast.tolist(),
                         spatial_weight_l1=float(abs(weights).sum())))
    return dict(cells=[n, transverse, transverse], count=result["count"], gates_us=GATES,
                first_mixed_s=active, next_mixed_s=other, rows=rows,
                first_minus_second_m=np.subtract(*[r["contrast_m"] for r in rows]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=12)
    parser.add_argument("--transverse", type=int, default=2)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    print(json.dumps((inputs if args.emit else study)(args.n, args.transverse), allow_nan=False))
