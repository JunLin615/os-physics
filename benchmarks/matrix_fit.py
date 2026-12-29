"""Separate thermal normal coupling from stiffness slopes with a second strain state."""
import argparse
import json
from math import pi, sqrt

import numpy as np

from os_physics import solve
from os_physics.identify import solve as fit


def forces(change, imposed):
    # Direct 2D tensor transformation for an in-plane normal strain.
    c, s = sqrt(3)/2, .5
    xx, yy = imposed[0]-1e-5*change, imposed[1]-1e-5*change
    a = c*c*xx+s*s*yy
    b = c*c*yy+s*s*xx
    first = change*(-a+.15*b)
    second = change*(.15*a+.5*b)
    return [1e5*(70*xx+c*c*first+s*s*second),
            1e5*(70*yy+s*s*first+c*c*second), 1e5*c*s*(first-second)]


def case(extended=True):
    mesh = solve(dict(kind="mesh", shape=[1]*3, size_m=[.01]*3, frame="bench"))
    nodes = mesh["nodes_m"]
    prefix = "structure/materials/0/stiffness_law/"
    bindings = {prefix+"slope_Pa_K/0/0": "first", prefix+"slope_Pa_K/1/1": "second",
                prefix+"slope_Pa_K/0/1": "coupling", prefix+"rotvec_rad/2": "yaw"}
    paths = ["structure/force_sections/"+path for path in ("x/force_N/0", "y/force_N/1", "y/force_N/0")]
    law = dict(axes=np.eye(3).tolist(), rotvec_rad=[0., 0., 0.],
               range_delta_K=[-20., 20.], slope_Pa_K=np.zeros((6, 6)).tolist())
    sections = {name: dict(origin_m=[.005]*3, normal=normal, side="plus")
                for name, normal in zip("xy", [[1, 0, 0], [0, 1, 0]])}
    runs = []
    for name, change, strain, held in (("restrained", 10., [0., 0.], False),
                                        ("stretch", 10., [.0002, 0.], not extended),
                                        ("cold", -15., [0., -.0001], True)):
        imposed = [[3*i+j, value*p[j]] for i, p in enumerate(nodes)
                   for j, value in enumerate([*strain, 0.])]
        structure = dict(frame="bench", nodes_m=nodes, tetrahedra=mesh["tetrahedra"],
                         materials=[dict(E_Pa=70e9, nu=0., alpha_per_K=1e-5, stiffness_law=law)],
                         material_ids=[0]*6, fixed=[], prescribed_m=imposed, force_sections=sections)
        model = dict(kind="assembly", structure=structure, reference_K=300., conductivity_W_mK=[4.],
                     fixed_K={str(i): 300+change for i in range(8)}, triangles=[], absorption=None,
                     observe=mesh["node_sets"]["z+"])
        runs.append(dict(name=name, model=model, bindings=bindings, holdout=held, observations=[
            dict(path=path, value=value, sigma=1.) for path, value in zip(paths, forces(change, strain))]))
    return dict(source="synthetic uniform strain, independent 1 N force uncertainty",
                initial=dict(first=-.85e9, second=.65e9, coupling=0., yaw=.3 if extended else pi/6),
                slope_scales=dict(first=1e9, second=1e9, coupling=1e9), experiments=runs, diagnose_null=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", choices=["restrained", "stretch"])
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit == "stretch")))
    else:
        for extended in (False, True):
            r = fit(**case(extended))
            print(json.dumps(dict(rank=r["rank"], estimates=r["estimates"], std=r["std"],
                                  cold_error_N=[row["error"] for row in r["holdout"][-3:]])))
