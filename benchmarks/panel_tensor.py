"""Independent tensor-product heat equation for a z-invariant strip sensor."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics._panel_history import _coverage
from .panel_strip import duration, step


def axis(nodes, order, strip=(0., 1.)):
    """Exact 1D mass, stiffness and cut-interval interpolation integrals."""
    if order not in (1, 2):
        raise ValueError("use linear or quadratic elements")
    knots = np.asarray(nodes, float)
    lo, hi = strip
    if (knots.ndim != 1 or knots.size < 2 or not np.isfinite(knots).all()
            or knots[0] != 0 or knots[-1] != 1 or min(np.diff(knots)) <= 0
            or not 0 <= lo < hi <= 1):
        raise ValueError("check unit interval mesh and strip")
    if order == 1:
        m = np.array([[2, 1], [1, 2]])/6
        k = np.array([[1, -1], [-1, 1]])
    else:
        m = np.array([[4, 2, -1], [2, 16, 2], [-1, 2, 4]])/30
        k = np.array([[7, -8, 1], [-8, 16, -8], [1, -8, 7]])/3
    n = order*(len(nodes)-1)+1
    M, K = np.zeros((n, n)), np.zeros((n, n))
    positions, gauge = np.zeros(n), np.zeros(n)
    for i, (a, b) in enumerate(zip(knots, knots[1:])):
        h = b-a
        ids = slice(order*i, order*(i+1)+1)
        M[ids, ids] += h*m
        K[ids, ids] += k/h
        positions[ids] = np.linspace(a, b, order+1)
        left, right = max(a, lo), min(b, hi)
        if left < right:
            center = ((left+right)/2-a)/h
            second = center**2+((right-left)/h)**2/12
            basis = ([1-center, center] if order == 1 else
                     [1-3*center+2*second, 4*(center-second), 2*second-center])
            gauge[ids] += np.array(basis)*(right-left)/(hi-lo)
    return positions, M, K, gauge


def compare(n, order, exponent=2., strip=(.55, .95), threshold_K=.5):
    if type(n) is not int or n <= 0 or not 0 < exponent < np.inf:
        raise ValueError("give positive n and exponent")
    if not .5 <= strip[0] < strip[1] <= 1 or not 0 < threshold_K < np.inf:
        raise ValueError("use warm half and positive threshold rise")
    length, k, cv = .01, 10., 1.e6
    grid = np.linspace(0., 1., n+1)
    _, mx, kx, _ = axis(1-(1-grid)**exponent, order)
    y, my, ky, gauge = axis(grid, order, strip)
    # Eliminate the thermostat. Keep all transverse natural boundary modes.
    rx, vx = eigh(kx[1:, 1:], mx[1:, 1:])
    ry, vy = eigh(ky, my)
    rates = (k/(cv*length**2)*(rx[:, None]+ry)).ravel()
    heat = my @ (2e6*length*(y-.5))
    # The surface delta and sensor both evaluate the axial mode at x=L.
    modes = (gauge @ vy)*(heat @ vy)
    derivative = np.outer(vx[-1]**2, modes).ravel()/(cv*length)
    peak_terms = derivative*(-np.expm1(-rates*.1)/rates)
    peak = float(peak_terms.sum())
    cool = float(peak_terms @ np.exp(-rates*.1))
    def segment(initial, slope):
        return _coverage(rates, slope, initial, .1, threshold_K, 1.e-9, allowance_K=1.e-10)
    on = segment(0., derivative)
    off = segment(peak, -rates*peak_terms)
    return dict(n=n, order=order, exponent=exponent, strip=strip, modes=len(rates),
                threshold_rise_K=threshold_K, switch_K=peak, final_K=cool,
                heating=on, cooling=off, hot_s=np.add(on["duration_s"], off["duration_s"]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[4, 8, 16, 32])
    parser.add_argument("--exponent", type=float, default=2.)
    parser.add_argument("--strip", type=float, nargs=2, default=[.55, .95])
    parser.add_argument("--threshold-rise-K", type=float, default=.5)
    args = parser.parse_args()
    print(json.dumps(dict(continuum_hot_s=duration(args.strip, args.threshold_rise_K, 512),
                          switch_and_tail_K=step(.1, args.strip, modes=512))))
    for n in args.divisions:
        for order in (1, 2):
            print(json.dumps(compare(n, order, args.exponent, args.strip, args.threshold_rise_K),
                             allow_nan=False))
