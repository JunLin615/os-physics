"""Can two discretizations agree with the target for one physical aperture?"""
import argparse
from fractions import Fraction
import json

import numpy as np

from os_physics.mesh import solve as mesh
from os_physics.project import run
from .base_probe_wave_audit import joint
from .base_probe_wave_drag import EDGES, POINT, SIZE, green, request


def replay(result):
    rows = result["witness"]
    positions = np.array([list(map(Fraction, row["offset_mm"])) for row in rows], float)
    weights = [Fraction(row["mass"]) for row in rows]
    if min(weights) <= 0 or sum(weights) != 1:
        raise ValueError("invalid common weights")
    reference = green(48)
    peaks = []
    for n, k, mirror in result["meshes"]:
        data = request(n, k)
        grid = mesh([n, k, k], list(SIZE), "bench", mirror_axes=mirror)
        data["structure"]["tetrahedra"] = grid["tetrahedra"]
        edges = EDGES*(1+result["witness_ppm"]*1.e-6)+result["witness_us"]*1.e-6
        data["relative_probes"] = {
            f"{name}{i}": dict(spec, point_m=[POINT[0], *(POINT[1:]+offset*.001)],
                              windows_s=np.column_stack((edges[:-1], edges[1:])).tolist())
            for name, spec in data["relative_probes"].items() for i, offset in enumerate(positions)}
        rows = run(data, "base_history")["relative_probes"]
        means = np.zeros_like(reference)
        for j, name in enumerate("xyz"):
            for i, weight in enumerate(weights):
                point, = rows[f"{name}{i}"]["candidates"]
                means[:, j] += float(weight)*np.asarray(point["predicted_m"])
        peaks.append(float(np.linalg.norm(means-reference, axis=1).max()*1.e9))
    return peaks


def study(cells=4, divisions=4, repeat=False, transverse=False, rate_ppm=0.):
    meshes = [(28, 2, ""), (40, 4, "yz") if transverse else (40, 2, "x")]
    result = joint(meshes, cells, divisions, rate_ppm=rate_ppm)
    result["separate_nm"] = [joint([m], cells, divisions, rate_ppm=rate_ppm)["minimum_peak_nm"] for m in meshes]
    if repeat:
        result["replay_nm"] = replay(result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=4)
    parser.add_argument("--divisions", type=int, default=4)
    parser.add_argument("--rate-ppm", type=float, default=0.)
    parser.add_argument("--repeat", action="store_true")
    parser.add_argument("--transverse", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
