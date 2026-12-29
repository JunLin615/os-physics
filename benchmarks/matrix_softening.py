"""Temperature-dependent normal-to-shear coupling under complete thermal restraint."""
import argparse
import json
import math

import numpy as np

from os_physics import solve


def case(order=2, angle=30.):
    mesh = solve(dict(kind="mesh", shape=[2]*3, size_m=[.01]*3, frame="bench"))
    slope = np.diag([-1e9, .5e9, 0., 0., 0., 0.])
    mat = dict(E_Pa=70e9, nu=0., alpha_per_K=1e-5,
               stiffness_law=dict(axes=np.eye(3).tolist(), rotvec_rad=[0., 0., math.radians(angle)],
                                  range_delta_K=[-25., 25.], slope_Pa_K=slope.tolist()))
    nodes = mesh["nodes_m"]
    structure = dict(frame="bench", nodes_m=nodes, tetrahedra=mesh["tetrahedra"],
                     materials=[mat], material_ids=[0]*len(mesh["tetrahedra"]),
                     fixed=list(range(3*len(nodes))), order=order, traction_jump_count=1,
                     force_sections=dict(mid=dict(origin_m=[0., .005, 0.], normal=[0., 1., 0.],
                                                  side="plus")))
    return dict(kind="assembly", structure=structure, reference_K=300., conductivity_W_mK=[4.],
                fixed_K={str(i): 300+2000*p[0] for i, p in enumerate(nodes)},
                triangles=[], absorption=None, observe=mesh["node_sets"]["z+"])


def reference(angle):
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    # Restrained thermal strain is spherical. Rotate the two normal stresses.
    sx = -1.5e9*c*s
    sy = -1e9*s*s+.5e9*c*c
    return np.array([-1e-9*400*sx/3, -1e-9*(70e9*10+400*sy/3),
                     -1e-11*(70e9*20/3+400*sy/4)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int)
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(args.emit)))
    else:
        for angle in (-30., 0., 30.):
            field = solve(case(angle=angle))["structure"]
            cut = field["force_sections"]["mid"]
            print(json.dumps(dict(angle_deg=angle, Fx_Fy_Mz=cut["force_N"][:2]+[cut["moment_Nm"][2]],
                                  analytical=reference(angle).tolist(),
                                  rms_Pa=field["traction_jumps"]["rms_Pa"])))
