"""Synthetic radial conduction from the bore to the outer wall."""
import argparse
import json
from math import log, pi
from os_physics import solve


def case(radial, sectors):
    mesh = solve(dict(kind="annulus", shape=[radial, sectors, 1], frame="bench",
                      inner_m=.01, outer_m=.02, height_m=.005))
    nodes = mesh["node_sets"]
    structure = {key: mesh[key] for key in ("nodes_m", "tetrahedra", "frame")}
    structure.update(materials=[dict(E_Pa=7e10, nu=.3, alpha_per_K=1e-5)],
                     material_ids=[0]*len(mesh["tetrahedra"]),
                     fixed=[3*i+j for i in nodes["z-"] for j in range(3)])
    fixed = {str(i): temp for name, temp in (("inner", 310), ("outer", 300)) for i in nodes[name]}
    return dict(kind="assembly", structure=structure, triangles=[], absorption=None,
                fixed_K=fixed, reference_K=300, conductivity_W_mK=[10], observe=nodes["z+"],
                metadata=dict(source="synthetic spacer", cold=nodes["outer"],
                              volume_ratio=mesh["volume_m3"]/mesh["circular_volume_m3"]))


def heat(request):
    result = solve(request)
    return sum(result["sink_W"][i] for i in request["metadata"]["cold"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", nargs=2, type=int)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(*args.emit)))
    else:
        exact = 2*pi*10*.005*10/log(2)
        for n, m in [(2, 12), (8, 12), (2, 48), (8, 48)]:
            request = case(n, m)
            flow = heat(request)
            print(n, m, dict(volume_ratio=request["metadata"]["volume_ratio"],
                             cold_W=flow, circular_W=exact, error_W=flow-exact))
