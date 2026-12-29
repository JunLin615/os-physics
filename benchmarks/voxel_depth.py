"""Synthetic two-layer thermal control. Optional Photonics CLI result on stdin."""
import json
from pathlib import Path
import sys

import numpy as np
from os_physics import solve

ROOT = Path(__file__).resolve().parents[1]


def case(calculation, n):
    mesh = solve(dict(kind="mesh", frame="bench", shape=[n, n, 2*n],
                      size_m=[2e-8, 2e-8, 4e-8], origin_m=[-1e-8]*3))
    bottom = mesh["node_sets"]["z-"]
    cells = mesh["tetrahedra"]
    structure = dict(nodes_m=mesh["nodes_m"], tetrahedra=cells, frame="bench",
                     materials=[dict(E_Pa=7e10, nu=.25, alpha_per_K=2e-5)],
                     material_ids=[0]*len(cells), fixed=[3*i+j for i in bottom for j in range(3)])
    return dict(kind="assembly", structure=structure, absorption=dict(calculation=calculation),
                triangles=[], conductivity_W_mK=[1.], fixed_K={str(i): 300 for i in bottom},
                reference_K=300, observe=mesh["node_sets"]["z+"]), mesh["faces"]["z+"]


def audit(calculation, n):
    problem, faces = case(calculation, n)
    result = solve(problem)
    top = np.array(result["temperature_K"])[faces]-300
    a, b = calculation["result"]["volume"]["power_W"]
    expected = (a*1e-8 + b*3e-8)/4e-16
    return dict(n=n, top_mean_K=float(top.mean()), analytic_rise_K=expected,
                max_error_K=float(abs(top-expected).max()), balance_W=result["balance_W"])


if __name__ == "__main__":
    saved = json.loads((ROOT/"examples/voxel.json").read_text())["calculation"]
    data = json.load(sys.stdin) if "-" in sys.argv else saved
    if "--emit" in sys.argv:
        print(json.dumps(case(data, 1)[0]))
    else:
        for n in (1, 2, 4):
            print(json.dumps(audit(data, n)))
