"""Limit each Q1 average to retain the sign of local heat exchange."""
import argparse
import json

import numpy as np
from scipy.sparse import diags

from .fixture_transfer import SIZE, basis
from .fixture_weighted import average


def limit(Q, d, B, force, H, excess, *, direct_nodes=None):
    """Return local smoothing fractions, contact watts and frozen Robin matrix."""
    t, u = H @ excess, B @ excess
    if not np.isfinite(t).all() or not np.isfinite(u).all():
        raise ValueError("expected finite temperature excess")
    entries = Q.tocoo()
    keep = (entries.data > 0.) & (force[entries.row] > 0.)
    i, j = entries.row[keep], entries.col[keep]
    bad = (np.sign(t[i]) != np.sign(u[j])) & (u[j] != 0.)
    a, b = abs(t[i[bad]]), abs(u[j[bad]])
    theta = np.ones_like(d)
    # A shared fraction per Q1 node maintains symmetry and total power.
    np.minimum.at(theta, j[bad], a/(a+b))
    if direct_nodes is not None:
        if direct_nodes.shape != d.shape or direct_nodes.dtype != bool:
            raise ValueError("expected a boolean support mask")
        theta[direct_nodes] = 0.
    raw = .4*force*(Q @ (1.-theta))
    smooth = .4*d*theta
    watts = raw*t+.4*force*(Q @ (theta*u))
    robin = H.T @ diags(raw) @ H+B.T @ diags(smooth) @ B
    return theta, watts, robin


def reversed_power(plane, crossing):
    """Exact reversed watts for the unlimited uniform-pressure ramp."""
    h = 1./plane
    c = min(crossing, 1.-crossing)
    if c >= h:
        return 0.
    slope = 1/3 if plane == 1 else 2/3
    start = max(0., (c-h/3)/slope)
    width = c-start
    return .4*width*(slope*(start+c)/2+h/3-c)


def ramp(plane, crossing=.12, order=8):
    """Uniform pressure, one newton, one kelvin end-to-end over the shoe."""
    if (type(plane) is not int or plane < 1 or type(order) is not int or order < 2
            or not 0. <= crossing <= 1.):
        raise ValueError("positive plane, order >=2 and normalized crossing in [0,1] required")
    # Split at the sign crossing and integrate y at each cell midpoint.
    s, w = np.polynomial.legendre.leggauss(order)
    edges = np.unique(np.r_[np.linspace(0., 1., plane+1), crossing])
    widths = np.diff(edges)[:, None]
    x = edges[:-1, None]+widths*(s+1)/2
    u, v = np.meshgrid(x.ravel(), (np.arange(2*plane)+.5)/(2*plane))
    points = np.column_stack((.9+.1*u.ravel(), v.ravel(), np.zeros(u.size)))*SIZE
    force = np.tile((widths*w/2).ravel(), 2*plane)/(2*plane)
    H = basis(points, (10, 2, 1), "P1")
    T = np.tile(np.arange(11)-9.-crossing, 6)
    Q, d, _, B = average(points, force, H, plane)
    theta, watts, robin = limit(Q, d, B, force, H, T)
    direct = .4*force*(H @ T)
    # Interpolate the limited Q1 term at the exact crossing. The raw term
    # vanishes there. A nonzero residual proves reversal on one side.
    xs = np.linspace(0., 1., plane+1)
    profile = (theta*(B @ T)).reshape(2*plane+1, plane+1)
    residual = .4*np.array([np.interp(crossing, xs, line) for line in profile])
    # The affine zero set is known independently. Disable averaging on
    # every support touching it, including those at a cell boundary.
    touching = np.tile(abs(xs-crossing) <= 1./plane+1e-14, 2*plane+1)
    _, safe, _ = limit(Q, d, B, force, H, T, direct_nodes=touching)
    row = dict(plane=plane, order=order, crossing=crossing,
               exact_reversed_W=reversed_power(plane, crossing),
               limited_crossing_max_W_per_N=abs(residual).max(),
               limited_nodes=int(np.count_nonzero(theta < 1.)),
               return_l1_W=abs(H.T @ watts-robin @ T).sum())
    for label, flux in (("averaged", .4*force*(Q @ (B @ T))), ("limited", watts),
                        ("support", safe)):
        row[label] = dict(reversed_abs_W=abs(flux[direct*flux < 0.]).sum(),
                          local_l1_W=abs(flux-direct).sum(),
                          power_error_W=flux.sum()-direct.sum(),
                          dissipation_WK=flux @ (H @ T))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--planes", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--orders", type=int, nargs="+", default=[4, 8, 16])
    parser.add_argument("--crossing", type=float, default=.12)
    args = parser.parse_args()
    for n in args.planes:
        for order in args.orders:
            print(json.dumps(ramp(n, args.crossing, order), allow_nan=False))
