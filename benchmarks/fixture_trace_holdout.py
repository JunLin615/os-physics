"""Compare boundary readouts at the same integration partition and start."""
import argparse
import json

import numpy as np

from .fixture_cross import PATH
from .fixture_feedback import study
from .fixture_transfer import SIZE, mesh


def compare(cut_plane=8, trace_planes=(0, 4, 8), reverse_z=True, gradient=False,
            max_steps=16):
    """Zero denotes direct thermal readout. All other traces use Q1 and its transpose."""
    if (type(cut_plane) is not int or cut_plane < 1 or cut_plane % 4
            or not trace_planes or any(type(n) is not int or n < 0 or (n and cut_plane % n)
                                       for n in trace_planes)):
        raise ValueError("cut count must be a common multiple of four and each positive trace")
    z = np.array(mesh((40, 8, 8), SIZE, "bench")["nodes_m"])[:, 2]
    seed = .1-.2*(1-z/SIZE[2]) if gradient else np.full_like(z, .1)
    for n in trace_planes:
        row = dict(trace_plane=n, cut_plane=cut_plane, reverse_z=reverse_z, gradient=gradient)
        try:
            row["run"] = study("P1", 4, 8, 1, 4, max_steps=max_steps,
                               reverse_z=reverse_z, trilinear=True, path_m=PATH,
                               initial_delta_K=seed, heater_W=1.e-5, cut_plane=cut_plane,
                               mechanical_cooling=bool(n), adjoint=bool(n), trace_plane=n or None)
        except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["run"] = dict(unresolved=str(exc))
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cut-plane", type=int, default=8)
    parser.add_argument("--trace-planes", type=int, nargs="+", default=[0, 4, 8])
    parser.add_argument("--reverse-z", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--gradient", action="store_true")
    parser.add_argument("--max-steps", type=int, default=16)
    for row in compare(**vars(parser.parse_args())):
        print(json.dumps(row, allow_nan=False), flush=True)
