"""Independent steady face mean for fixed flux on the triangular prism."""
import argparse
import json

import numpy as np

from .feedback_solid import L
from .feedback_solid_branches import setup
from .feedback_solid_grade import grade


def mean_rise(watts, modes, width=.16, conductivity=100.):
    """Watts on the intercepted triangle, width normalized to the prism leg."""
    if (type(modes) is not int or modes < 0 or not 0 < width <= 1
            or not 0 < watts < np.inf or not 0 < conductivity < np.inf):
        raise ValueError("nonnegative cutoff, positive watts and conductivity, width in (0,1]")
    # Reflect across x+y=L. The full square receives twice the heat.
    # Odd Neumann modes vanish. The illuminated-area mean tests the
    # solution with the same top hat, so each coefficient occurs twice.
    p = np.arange(modes+1, dtype=float)
    a = 2*np.sinc(width*p)**2
    a[0] = 1.
    total = 0.
    for i in range(0, len(p), 64):
        wave = 2*np.pi*np.hypot(p[i:i+64, None], p)
        impedance = np.divide(np.tanh(wave), wave, out=np.ones_like(wave), where=wave > 0)
        total += a[i:i+64] @ impedance @ a
    scale = 2*watts/(conductivity*L)
    # Parseval sum of the one-dimensional squared coefficients is 1/width.
    # Any omitted mode pair has wave number at least 2*pi*(modes+1).
    tail = max(0., width**-2-a.sum()**2)/(2*np.pi*(modes+1))
    return dict(modes=modes, rise_K=float(total*scale), tail_K=float(tail*scale))


def compare(n, depth, horizontal, vertical, watts=.1, modes=256):
    ref = mean_rise(watts, modes)
    axes = grade(n, depth, horizontal, vertical)
    _, _, weights, _, B, _, response, *_ = setup(n, depth, 2, axis_fractions=axes)
    hit = float(weights.sum())
    if abs(hit-.5) > 1e-12:
        raise RuntimeError("expected half of a centered square")
    # Integrate a uniform flux and the P1 temperatures on the same footprint.
    shares = weights/hit
    d = response @ (watts*shares)
    mean = float(shares @ (B @ d))
    return dict(n=n, depth=depth, horizontal=horizontal, vertical=vertical,
                absorbed_W=watts, intercepted_fraction=hit, rise_K=mean,
                reference=ref, truncated_minus_mesh_K=ref["rise_K"]-mean)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4, 6, 8])
    p.add_argument("--depth", type=int, default=4)
    p.add_argument("--modes", type=int, default=256)
    p.add_argument("--watts", type=float, default=.1)
    args = p.parse_args()
    for n in args.n:
        for horizontal in (1., 2.):
            for vertical in (1., 2.):
                row = compare(n, args.depth, horizontal, vertical, args.watts, args.modes)
                print(json.dumps(row, allow_nan=False), flush=True)
