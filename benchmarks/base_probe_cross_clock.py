"""Check the last finite Ritz comparison under independent edge shifts."""
import argparse
from itertools import product
import json

import numpy as np

from .base_probe_reversal import COUNT, LIMIT, patch_modes
from .base_probe_staggered import CROSS, TAU
from .base_sync import _propagate


def evaluate(p, count, edges):
    square, projection, loads = patch_modes(p, count)
    force = -CROSS.drive @ loads
    samples, inverse = np.unique(edges.ravel(), return_inverse=True)
    windows = np.diff(edges, axis=1)
    # The initial sensor contribution is identical for all three runs
    # at each given gate. Work on the zero-state response throughout.
    def means(n):
        areas = []
        for read in projection:
            values = _propagate(square[:n], read[:n], force[:, :n], CROSS.times,
                                samples, 20+.0001*square[:n], TAU, False, integrate=True)
            areas.append(values[inverse].reshape(edges.shape))
        return np.diff(np.stack(areas, axis=-1), axis=1)[:, 0, :]/windows

    full = means(len(square))
    return (means(count) if count else full), full


def study(offsets_us, *, low=5, high=7, count=COUNT):
    offsets = sorted(set([0., *offsets_us]))
    shifts = np.array(list(product(offsets, repeat=2)))
    edges = CROSS.windows[-1]+1e-6*shifts
    if not (np.all(edges[:, 0] >= CROSS.times[0]) and np.all(edges[:, 1] <= CROSS.times[-1])
            and np.all(np.diff(edges) > 0)):
        raise ValueError("require ordered edges inside the pulse record")
    retained, coarse = evaluate(low, count, edges)
    _, fine = evaluate(high, None, edges)
    rows = []
    for i, pair in enumerate(shifts):
        delta = retained[i]-fine[i]
        distance = float(np.linalg.norm(delta))
        rows.append(dict(shifts_us=pair.tolist(), window_s=edges[i].tolist(),
                         tail_m=(retained[i]-coarse[i]).tolist(),
                         space_m=(coarse[i]-fine[i]).tolist(),
                         difference_m=delta.tolist(), norm_m=distance, within=distance <= LIMIT))
    return dict(degrees=[low, high], count=count, limit_m=LIMIT, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets-us", type=float, nargs="+", default=[-50, -10, -1, 1, 10, 50])
    args = parser.parse_args()
    print(json.dumps(study(args.offsets_us), allow_nan=False))
