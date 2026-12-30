"""Refine the target pad and restore reflection symmetry of the signed pulse."""
import argparse
import json

import numpy as np

from os_physics import mesh
from os_physics.project import run
from .import_loads import pulse


def _target(n, mirror, shape=None, axis_fractions=None, mirror_depth=False):
    # Local z becomes -y after the registered quarter turn.
    grid = mesh.solve(shape if shape is not None else [n]*3, [.01]*3, "pad",
                      mirror_axes=("z" if mirror else "")+("y" if mirror_depth else ""),
                      axis_fractions=axis_fractions)
    nodes = grid["nodes_m"]
    rows = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$PhysicalNames", "3",
            '2 1 "mount"', '2 2 "joint"', '3 3 "pad"', "$EndPhysicalNames",
            "$Nodes", str(len(nodes))]
    for i, xyz in enumerate(nodes, 1):
        rows.append(" ".join(map(str, [i, *xyz])))
    elements = []
    for kind, tag, cells in ((2, 1, grid["faces"]["x-"]), (2, 2, grid["faces"]["x+"]),
                             (4, 3, grid["tetrahedra"])):
        for cell in cells:
            elements.append(" ".join(map(str, [len(elements)+1, kind, 2, tag, tag,
                                                 *(i+1 for i in cell)])))
    rows.extend(["$EndNodes", "$Elements", str(len(elements)), *elements, "$EndElements"])
    return "\n".join(rows)


def case(n, mirror, **grid):
    data = pulse(1)
    data["rebuilt"].update(text=_target(n, mirror, **grid), length_m=1.)
    return data


def compare(n, mirror):
    result = run(case(n, mirror), "import_loads")
    row = dict(n=n, mirror=mirror)
    for name, series in result["continuous"].items():
        obs = series["observation"]
        row[name] = dict(end_rise_K=obs[0]["end_K"]-300,
                         local_span_K=float(np.ptp(series["history_K"][1])),
                         hot_s=np.sum([r["alarm"]["duration_s"] for r in obs], axis=0).tolist())
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[1, 2, 4])
    args = parser.parse_args()
    for n in args.divisions:
        for mirror in ([False, True] if n % 2 == 0 else [False]):
            print(json.dumps(compare(n, mirror), allow_nan=False))
