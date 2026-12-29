"""Synthetic MSH pads with a crossed interface diagonal after placement."""
import json
from pathlib import Path


def request():
    raw = (Path(__file__).parents[1]/"examples/pad.msh").read_text()
    mesh = dict(text=raw, length_m=.001)
    mount = dict(mount=[0,1,2])
    turn = dict(local_frame="pad", axes=[[-1,0,0],[0,-1,0],[0,0,1]], origin_m=[.02,.01,0])
    return dict(frame="bench", bodies=dict(
        hot=dict(mesh=mesh, fixed_axes=mount, fixed_K=dict(mount=320)),
        cold=dict(mesh=dict(mesh, placement=turn), fixed_axes=mount, fixed_K=dict(mount=290))),
        materials=dict(pad=dict(E_Pa=1e9, nu=0)),
        pairs=[dict(a=["hot","joint"], b=["cold","joint"], kn_Pa_m=1e11,
                    kt_Pa_m=1e10, preload_Pa=3e5, mu=.3, slope_W_KN=.01)],
        thermal=dict(conductivity_W_mK=dict(pad=10), reference_K=300))


if __name__ == "__main__":
    print(json.dumps(request()))
