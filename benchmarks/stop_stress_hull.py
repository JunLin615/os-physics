"""One continuum guide offset range over a convex family of synthetic inputs."""
import argparse
from itertools import product
import json

import numpy as np

from benchmarks.stop_stress import K, W, _snapshot, space, trials


def _switch(d, beta):
    """Bound mean complementary products over every convex combination of histories."""
    m = .5-beta/6
    cross = 1/6-beta**2/30
    # For each vertex form q/k and slack at both ends. For fixed weights,
    # the time-mean product is a quadratic form in the common weights.
    positive, slack = np.maximum(d, 0.), np.maximum(-d, 0.)
    def pair(a, b):
        return np.einsum("itk,jtk->tij", a, b)*W**2/d.shape[-1]

    weights = [(1-m-cross)[:, None, None], cross[:, None, None], (m-cross)[:, None, None]]
    rows = pair(positive[:, :-1], slack[:, :-1])*weights[0]
    rows += (pair(positive[:, :-1], slack[:, 1:])+pair(positive[:, 1:], slack[:, :-1]))*weights[1]
    rows += pair(positive[:, 1:], slack[:, 1:])*weights[2]
    symmetric = .5*(rows+rows.transpose(0, 2, 1))
    # At least 1/n of the product weights occur on the diagonal.
    diag = symmetric.diagonal(axis1=1, axis2=2).max(axis=1)
    return diag+(1-1/len(d))*(symmetric.max(axis=(1, 2))-diag)


def study(vertices, degree=5, pixels=48, panels=48):
    """Rows are load (N), guide skew (nm), gap change (nm)."""
    vertices = np.asarray(vertices, float)
    if (vertices.ndim != 2 or vertices.shape[1] != 3 or not len(vertices)
            or not np.isfinite(vertices).all() or degree < 3 or pixels < 1 or panels < 1):
        raise ValueError("finite input triples, degree >=3 and positive counts required")
    x, scale, remainder = space(degree)
    times = np.linspace(0., .5, panels+1)
    rows = []
    for load, skew, gap in vertices:
        u, end = trials(degree, skew, load, times, gap_nm=gap)
        rows.append([_snapshot(degree, x, scale, remainder, pixels, skew, load, t, v, a, gap)
                     for t, v, a in zip(times, u, end)])
    d, moments, bulk, variance, upper = [
        np.array([[sample[i] for sample in row] for row in rows]) for i in range(5)]
    if np.any(upper[:, -1] >= 0):
        raise ValueError("no common tail clearance")
    # Combine trial fields with the same weights across all times.
    # R is convex. A ratio of positive affine functions is bounded
    # by its vertex ratios, so this covers every tail.
    tails = np.max(9.*bulk[:, -1]/(-4*upper[:, -1]))
    beta = 1/(2*np.arange(panels)+1)
    m = .5-beta/6
    def blend(values):
        return (1-m)*values[:, :-1]+m*values[:, 1:]
    product_bound = _switch(d.reshape(len(vertices), panels+1, -1), beta)
    square = blend(K*bulk+K**2*variance).max(axis=0)/4+K**2*product_bound
    radius = np.sqrt(square).mean()*W*np.array([1., W/np.sqrt(12), W/np.sqrt(12)])
    values = np.stack([blend(moments[:, :, i]).mean(axis=1) for i in range(3)], axis=1)
    low = values-radius-tails*np.array([0., W/2, W/2])
    high = values+radius+tails*np.array([1., W/2, W/2])
    offset = None
    if low[:, 0].min() > 0.:
        # For fixed choices of moment and impulse ends, each quotient
        # is linear fractional, so it takes its extrema at vertices.
        ends = np.stack((low, high), axis=2)
        ratios = ends[:, 1:, :, None]/ends[:, :1, None, :]
        axes = (0, 2, 3)
        offset = np.column_stack((ratios.min(axis=axes), ratios.max(axis=axes))).tolist()
    return dict(vertices=vertices.tolist(), degree=degree, pixels=pixels, panels=panels,
                impulse_N_s=[max(0., float(low[:, 0].min())), float(high[:, 0].max())],
                offset_m=offset, tail_impulse_upper_N_s=float(tails))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--degree", type=int, default=5)
    parser.add_argument("--pixels", type=int, default=48)
    parser.add_argument("--panels", type=int, default=48)
    parser.add_argument("--load-N", type=float, nargs=2, default=[.48, .52])
    parser.add_argument("--skew-nm", type=float, nargs=2, default=[-.27, -.23])
    parser.add_argument("--gap-nm", type=float, nargs=2, default=[-.02, .02])
    parser.add_argument("--paired", action="store_true")
    args = parser.parse_args()
    family = zip if args.paired else product
    corners = list(dict.fromkeys(family(args.load_N, args.skew_nm, args.gap_nm)))
    print(json.dumps(study(corners, args.degree, args.pixels, args.panels), allow_nan=False))
