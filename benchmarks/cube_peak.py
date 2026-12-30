"""Bound worst-case steady peak for a fixed detector and synthetic two-region heating."""
import argparse
import json

import numpy as np

from benchmarks.cube_probe import PROBE, basis, heat, series


def feasible(n, interval):
    """Inner and outer share intervals via affine probe responses with truncation radii."""
    a, b = [series(heat(w)[0], PROBE, (n, n, n//2)) for w in (0., 1.)]
    left, right = interval
    if not np.isfinite(interval).all() or left > right:
        raise ValueError("require an ordered finite probe interval")
    def bounds(sign):
        return [r["mean_K"]+sign*r["tail_K"] for r in (a, b)]
    def crossing(pair, value):
        lo, hi = pair
        if hi <= lo:
            raise ValueError("unresolved slope")
        return (value-lo)/(hi-lo)
    def band(sign):
        lo = max(0., crossing(bounds(sign), left))
        hi = min(1., crossing(bounds(-sign), right))
        return [lo, hi] if lo <= hi else None
    return dict(inner=band(-1), outer=band(1), endpoints=[a, b])


def peak(q, n, cells, decay=12.):
    """Box-domain bounds in K, k=1 W/(m K), ignoring floating roundoff."""
    if (np.shape(q) != (2, 4, 4) or not np.isfinite(q).all() or np.min(q) < 0
            or not np.isfinite(decay) or decay <= 0):
        raise ValueError("require nonnegative sources and positive decay")
    if any(type(v) is not int or v < 2 or v % 2 for v in (n, cells)):
        raise ValueError("use positive even lateral mode and cell counts")
    matrices, values, squares = [], [], []
    lengths = np.array([80., 80., 40.])*1e-9
    cutoff = (np.pi*n/lengths[0])**2
    tau = decay/cutoff
    step = lengths[0]/cells
    for i, length in enumerate((80, 80, 40)):
        count = n if i < 2 else n//2
        edges = np.arange(0, length+1, 20)
        freq, avg = basis(count, length, edges[:-1], edges[1:], i == 2)
        matrices.append(avg/(len(edges)-1))
        grid = np.linspace(0., length, (cells if i < 2 else cells//2)+1)
        values.append(basis(count, length, grid, grid, i == 2)[1])
        squares.append(freq**2)
    x, y, z = squares
    lam = x+y[:, None]+z[:, None, None]
    source = np.einsum("zyx,ix,jy,kz->kji", q, *matrices, optimize=True)
    coefficients = source*np.exp(-tau*lam)/lam
    field = np.einsum("kji,ix,jy,kz->zyx", coefficients, *values, optimize=True)
    index = np.unravel_index(field.argmax(), field.shape)
    center = float(field[index])
    # Positivity and contraction of the mixed-boundary heat semigroup.
    early = float(q.max()*tau)
    # Cauchy-Schwarz on omitted modes. Each 1D Gaussian sum is at most
    # its zero term plus the integral on [0,infinity).
    trace = np.prod(1+lengths/(2*np.sqrt(np.pi*tau)))
    tail = np.sqrt(np.mean(q*q)*8*trace)*np.exp(-decay/2)/cutoff
    # Sum 1D linear interpolation errors. Each axis interpolation is a
    # contraction and |phi| <= sqrt(8) on this box.
    spatial = step**2/8*np.sqrt(8)*np.sum(abs(coefficients)*lam)
    return dict(grid_peak_K=center, point_m=(np.array(index[::-1])*step+[-2e-8,-6e-8,-2e-8]).tolist(),
                early_K=early, spectral_K=float(tail), interpolation_K=float(spatial),
                lower_K=float(center-tail), upper_K=float(center+tail+early+spatial))


def study(n=32, cells=64, interval=(.003758850306, .004158850306)):
    box = feasible(n, interval)
    rows = {}
    result = dict(n=n, cells=cells, observation_K=interval, shares=box, runs=rows)
    for key in ("inner", "outer"):
        if box[key] is None:
            result["unresolved"] = "no "+key+" interval"
            continue
        rows[key] = [dict(share=u, **peak(heat(u)[0], n, cells)) for u in box[key]]
    if "outer" in rows:
        result["worst_upper_K"] = max(r["upper_K"] for r in rows["outer"])
    if "inner" in rows:
        result["worst_lower_K"] = max(r["lower_K"] for r in rows["inner"])
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=32)
    p.add_argument("--cells", type=int, default=64)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
