"""Compare boundary readouts at the same integration partition and start."""
import argparse
import json

import numpy as np

from .fixture_cross import PATH
from .fixture_feedback import study
from .fixture_transfer import SIZE, mesh


def compare(cut_plane=8, trace_planes=(0, 4, 8), reverse_z=True, gradient=False,
            max_steps=16, *, mechanical_plane=1, mechanical_layers=4, probes=None, weighted=False):
    """Zero denotes direct thermal readout. All other traces use Q1 and its transpose."""
    if (type(cut_plane) is not int or cut_plane < 1 or cut_plane % 4
            or type(mechanical_plane) is not int or mechanical_plane < 1
            or cut_plane % mechanical_plane or not trace_planes
            or any(type(n) is not int or n < 0 or (n and cut_plane % n) for n in trace_planes)):
        raise ValueError("cut count must be a common multiple of both volume factors and each trace")
    if type(mechanical_layers) is not int or mechanical_layers < 1 or type(gradient) is not bool:
        raise ValueError("expected positive mechanical layer count and boolean gradient")
    z = np.array(mesh((40, 8, 8), SIZE, "bench")["nodes_m"])[:, 2]
    seed = .1-.2*(1-z/SIZE[2]) if gradient else np.full_like(z, .1)
    for n in trace_planes:
        row = dict(trace_plane=n, cut_plane=cut_plane, reverse_z=reverse_z, gradient=gradient)
        try:
            row["run"] = study("P1", 4, 8, mechanical_plane, mechanical_layers,
                               max_steps=max_steps, probes=probes,
                               reverse_z=reverse_z, trilinear=True, path_m=PATH,
                               initial_delta_K=seed, heater_W=1.e-5, cut_plane=cut_plane,
                               mechanical_cooling=bool(n), adjoint=bool(n), trace_plane=n or None,
                               weighted=weighted and bool(n))
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["run"] = dict(unresolved=str(exc))
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mechanical-plane", type=int, default=1)
    parser.add_argument("--mechanical-layers", type=int, default=4)
    parser.add_argument("--cut-plane", type=int, default=8)
    parser.add_argument("--trace-planes", type=int, nargs="+", default=[0, 4, 8])
    parser.add_argument("--reverse-z", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--weighted", action="store_true")
    parser.add_argument("--gradient", action="store_true")
    parser.add_argument("--max-steps", type=int, default=16)
    for row in compare(**vars(parser.parse_args())):
        print(json.dumps(row, allow_nan=False), flush=True)
