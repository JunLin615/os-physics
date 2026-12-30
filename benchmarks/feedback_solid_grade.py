"""Grade prism nodes at the optical footprint and through the heated skin."""
import argparse
import json

import numpy as np

from .feedback_solid_branches import setup
from .feedback_solid_fold import turn


def grade(n, depth, horizontal, vertical):
    if not all(0 < v < np.inf for v in (horizontal, vertical)):
        raise ValueError("use positive finite grading powers")
    t = np.linspace(-1., 1., n+1)
    lateral = .5*(1+np.sign(t)*abs(t)**horizontal)
    z = np.linspace(0., 1., depth+1)**vertical
    return dict(x=lateral.tolist(), y=lateral.tolist(), z=z.tolist())


def compare(n, depth, order, powers=(1., 2.), rises=(10., 14.)):
    for horizontal in powers:
        for vertical in powers:
            axes = grade(n, depth, horizontal, vertical)
            system = setup(n, depth, order, axis_fractions=axes)
            case, points, weights, _, _, active, *_ = system
            for rise in rises:
                row = dict(n=n, depth=depth, order=order, initial_rise_K=rise,
                           horizontal=horizontal, vertical=vertical, axis_fractions=axes,
                           cells=len(case["structure"]["tetrahedra"]), active_nodes=len(active),
                           rays=len(points), intercepted_fraction=float(weights.sum()))
                try:
                    row.update(turn(system, rise))
                except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                    row.update(unresolved=str(exc))
                yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=6)
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--powers", type=float, nargs="+", default=[1., 2.])
    p.add_argument("--rises", type=float, nargs="+", default=[10., 14.])
    for result in compare(**vars(p.parse_args())):
        print(json.dumps(result, allow_nan=False), flush=True)
