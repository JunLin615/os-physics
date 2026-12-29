"""Can conductivity and expansion share one mounting rotation?"""
import argparse
import json
import math

from os_physics import solve
from os_physics.identify import solve as fit


def case(tied=False):
    mesh = solve(dict(kind="mesh", shape=[1]*3, size_m=[.01]*3, frame="bench"))
    points = mesh["nodes_m"]
    x = points.index([.01, 0., 0.])
    y = points.index([0., .01, 0.])
    axes = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    expansion = dict(axes=axes, alpha_per_K=[1e-5, 2e-6, 4e-6], rotvec_rad=[0., 0., 0.])
    structure = dict(frame="bench", nodes_m=points, tetrahedra=mesh["tetrahedra"],
                     material_ids=[0]*6, fixed=[0, 1, 2, 3*x+1, 3*x+2, 3*y+2],
                     materials=[dict(E_Pa=70e9, nu=.23, principal_expansion=expansion)])
    material = dict(axes=axes, principal_W_mK=[10., 2., 4.], rotvec_rad=[0., 0., 0.])
    base = dict(kind="assembly", structure=structure, conductivity_W_mK=[material],
                reference_K=300., absorption=None, triangles=[], observe=mesh["node_sets"]["z+"])
    thermal = dict(base, fixed_K={str(i): 300+1000*p[0] for i, p in enumerate(points)},
                   heat_sections=dict(cut=dict(origin_m=[0., .005, 0.], normal=[0., 1., 0.], side="plus")))
    initial = dict(conduction=0.)
    if not tied:
        initial.update(expansion=0.)
    bindings = {"conductivity_W_mK/0/rotvec_rad/2": "conduction",
                "structure/materials/0/principal_expansion/rotvec_rad/2":
                    "conduction" if tied else "expansion"}
    runs = [dict(name="gradient", model=thermal, holdout=False,
                 bindings=bindings,
                 observations=[dict(path="heat_sections/cut/net_W", value=-.2, sigma=.002)])]
    for change in (10, -20):
        model = dict(base, fixed_K={str(i): 300+change for i in range(8)})
        shear = .01*change*8e-6*math.sin(math.radians(-20))
        runs.append(dict(name=f"uniform {change}", model=model, holdout=change < 0,
                         bindings=bindings,
                         observations=[dict(path=f"structure/displacement_m/{y}/0", value=shear, sigma=4e-9)]))
    return dict(source="synthetic 15 degree conduction and -10 degree expansion, 2 mW and 4 nm errors",
                initial=initial, experiments=runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["tied", "separate"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "tied")))
    else:
        for tied in (True, False):
            result = fit(**case(tied))
            print(json.dumps({k: result[k] for k in ("estimates", "std", "chi_square", "holdout")}))
