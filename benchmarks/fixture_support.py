"""Find Q1 supports touching a P1 bath crossing, including unsampled corners."""
import argparse
import json
from math import lcm

import numpy as np

from .fixture_reversal import limit
from .fixture_weighted import average


def extrema(corners, plane):
    """Bounds over closed Q1 supports, in x-fast node order.

    corners[i,j] holds thermal excess at shoe x-index i and y-index j.
    The P1 triangles use the rising diagonal on each rectangle.
    """
    a = np.asarray(corners, float)
    if (type(plane) is not int or plane < 1 or a.ndim != 2 or len(a) < 2
            or a.shape[1] != 2*len(a)-1 or not np.isfinite(a).all()):
        raise ValueError("expected finite (p+1, 2p+1) shoe and positive trace factor")
    p = len(a)-1
    common = lcm(p, plane)
    m, n = common//p, common//plane
    x = np.arange(common+1)[:, None]
    y = np.arange(2*common+1)[None, :]
    i, j = np.minimum(x//m, p-1), np.minimum(y//m, 2*p-1)
    u, v = (x-i*m)/m, (y-j*m)/m
    grid = ((1.-np.maximum(u, v))*a[i, j]+np.minimum(u, v)*a[i+1, j+1]
            +np.maximum(u-v, 0.)*a[i+1, j]+np.maximum(v-u, 0.)*a[i, j+1])
    # Each trace cell is tiled by common triangles, so all extrema are
    # attained on this grid, even for non-nested refinement factors.
    window = np.lib.stride_tricks.sliding_window_view(grid, (n+1, n+1))[::n, ::n]
    bounds = []
    for reduce in (np.min, np.max):
        cells = np.pad(reduce(window, axis=(2, 3)), 1, mode="edge")
        nodes = reduce(np.lib.stride_tricks.sliding_window_view(cells, (2, 2)), axis=(2, 3))
        bounds.append(nodes.T.ravel())
    return tuple(bounds)


def holdout(corners, plane, points, force, H, temperature, bath):
    """Change only the bath in postprocessing. No pressure or thermal update."""
    lo, hi = extrema(corners-bath, plane)
    Q, d, _, B = average(points, force, H, plane)
    mask = (lo <= 0.) & (hi >= 0.)
    t = temperature-bath
    direct = .4*force*(H @ t)
    _, safe, A = limit(Q, d, B, force, H, t, direct_nodes=mask)
    averaged = .4*force*(Q @ (B @ t))
    return dict(active=int(np.count_nonzero(d)), protected=int(np.count_nonzero(mask & (d > 0.))),
                reversed_W=abs(averaged[averaged*direct < 0.]).sum(),
                protected_reversed_W=abs(safe[safe*direct < 0.]).sum(),
                local_l1_W=abs(averaged-direct).sum(), protected_l1_W=abs(safe-direct).sum(),
                return_l1_W=abs(H.T @ safe-A @ t).sum(), power_error_W=safe.sum()-direct.sum())


if __name__ == "__main__":
    from .fixture_feedback import study
    from .fixture_trace_exact import frozen

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reverse-z", action="store_true")
    parser.add_argument("--ratios", type=int, nargs="+", default=[1, 2])
    parser.add_argument("--bath-K", type=float, default=299.98)
    args = parser.parse_args()
    source = study("P1", 4, 8, 1, 4, trilinear=True, reverse_z=args.reverse_z,
                   heater_W=1.e-5, include_temperature=True,
                   initial_delta_K=np.full(41*9*9, .1))
    print(json.dumps(frozen(source, args.ratios, bath_K=args.bath_K), allow_nan=False))
