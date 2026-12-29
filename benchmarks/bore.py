"""Synthetic annular insert under a uniform radial preload, plane strain."""
import argparse
import json
import numpy as np
from os_physics import solve


def case(n, sectors, order):
    if sectors % 4:
        raise ValueError("use multiples of four for datum rays")
    ring = solve(dict(kind="annulus", frame="bench", shape=[n, sectors, 1], inner_m=.01,
                      outer_m=.02, height_m=.005))
    stride = (n+1)*sectors
    fixed = [3*i+2 for i in range(len(ring["nodes_m"]))]
    fixed += [1, 3*(stride//2)+1, 3*(stride//4)]
    return dict(kind="solid", frame="bench", nodes_m=ring["nodes_m"], order=order, fixed=fixed,
                tetrahedra=ring["tetrahedra"], material_ids=[0]*len(ring["tetrahedra"]),
                materials=[dict(E_Pa=7e10, nu=.3)],
                tractions=[[face, dict(pressure_Pa=1e5)] for face in ring["faces"]["inner"]],
                metadata=dict(inner=ring["node_sets"]["inner"], source="synthetic radial preload"))


def compare(request):
    result = solve(request)
    ids = request["metadata"]["inner"]
    u = np.array(result["displacement_m"])[ids, :2]
    x = np.array(request["nodes_m"])[ids, :2]
    radial = (x*u).sum(axis=1)/.01
    exact = (1+.3)*1e5*.01/(7e10*3)*(1-2*.3+4)
    return dict(mean_nm=float(radial.mean()*1e9), circular_nm=exact*1e9,
                worst_vertex_nm=float(abs(radial-exact).max()*1e9))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", nargs=3, type=int)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(*args.emit)))
    else:
        for counts in [(2, 16, 1), (2, 16, 2), (4, 32, 1), (4, 32, 2)]:
            print(counts, compare(case(*counts)))
