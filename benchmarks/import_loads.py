"""Generate a synthetic pad with reversed load and clamp diagonals."""
import argparse
import json
from pathlib import Path

from os_physics.gmsh import read


def request():
    text = (Path(__file__).parents[1]/"examples/pad.msh").read_text()
    mesh = dict(text=text, length_m=.001)
    turn = dict(local_frame="pad", axes=[[1, 0, 0], [0, 0, 1], [0, -1, 0]],
                origin_m=[0, .01, 0])
    y = [p[1] for p in read(frame="bench", **mesh)["nodes_m"]]
    return dict(frame="bench", reference=mesh, rebuilt=dict(mesh, placement=turn),
                panels=dict(joint=dict(flux_W_m2=[2e6*(v-.005) for v in y],
                                       traction_Pa=[[2e7*v, 0, 0] for v in y])),
                fixed_axes=dict(mount=[0, 1, 2]), fixed_K=dict(mount=300),
                reference_K=300, conductivity_W_mK=dict(pad=10),
                materials=dict(pad=dict(E_Pa=7e10, nu=.22, alpha_per_K=8e-6)),
                observe="joint", quadratic=True)


def pulse(steps):
    if type(steps) is not int or steps < 1:
        raise ValueError("give positive steps per segment")
    series = dict(times_s=[.1*i/steps for i in range(2*steps+1)],
                  capacity_J_m3K=dict(pad=1e6), compare_capacity=True,
                  alarm=dict(threshold_K=300.03, resolution_s=1e-8, allowance_K=1e-10),
                  power_scale=dict(joint=[1]*steps+[0]*steps))
    return dict(request(), pulse=series)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", type=int)
    args = parser.parse_args()
    print(json.dumps(request() if args.steps is None else pulse(args.steps), allow_nan=False))
