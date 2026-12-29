"""Generate a synthetic pad with reversed load and clamp diagonals."""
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


if __name__ == "__main__":
    print(json.dumps(request(), allow_nan=False))
