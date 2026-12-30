"""Independent z-invariant strip with a finite, thermally conducting probe."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics._panel_history import _coverage
from .panel_tensor import axis
from .panel_robin import STRIP


def contact(n, strip=STRIP):
    """Cut the uniform Q2 trace at exact strip endpoints before squaring."""
    lo, hi = strip
    matrix = np.zeros((2*n+2, 2*n+2))
    pts, weights = np.polynomial.legendre.leggauss(3)
    for i in range(n):
        a, b = max(lo, i/n), min(hi, (i+1)/n)
        if a >= b:
            continue
        u = 2*(n*((a+b)/2+pts*(b-a)/2)-i)-1
        basis = np.column_stack((u*(u-1)/2, 1-u*u, u*(u+1)/2, -np.ones(3)))
        idx = [2*i, 2*i+1, 2*i+2, -1]
        matrix[np.ix_(idx, idx)] += (b-a)/2*basis.T @ (weights[:, None]*basis)
    return matrix


def system(nx, ny, h, lead, shield=False, *, sink=None):
    """Optional x=0 film coefficient in W/(m² K), None for a thermostat."""
    if (any(type(n) is not int or n < 1 for n in (nx, ny))
            or not 0 < h < np.inf or not 0 <= lead < np.inf):
        raise ValueError("give positive grid counts and h, nonnegative lead")
    _, mx, kx, _ = axis(1-np.linspace(1., 0., nx+1)**2, 2)
    y, my, ky, _ = axis(np.linspace(0., 1., ny+1), 2)
    if sink is None:
        mx, kx = mx[1:, 1:], kx[1:, 1:]
    elif 0 <= sink < np.inf:
        kx[0, 0] += sink/1000
    else:
        raise ValueError("give a nonnegative finite sink coefficient")
    # 10 mm cube: cv L^3 = 1 J/K, k L = .1 W/K, 1000 L^2 = .1 W/K.
    if not shield:
        kx[-1, -1] += 1
    K = np.pad(.1*(np.kron(kx, my)+np.kron(mx, ky)), ((0, 1), (0, 1)))
    M = np.pad(np.kron(mx, my), ((0, 1), (0, 1)))
    trace = slice(-len(y)-1, None)
    K[trace, trace] += h*1e-4*contact(ny)
    if shield:
        # Independently assemble the two exposed intervals, not a difference.
        for span in ((0., STRIP[0]), (STRIP[1], 1.)):
            K[-len(y)-1:-1, -len(y)-1:-1] += .1*contact(ny, span)[:-1, :-1]
    K[-1, -1] += lead
    M[-1, -1] = .005*K[-1, -1]
    q = np.zeros(len(K))
    q[-len(y)-1:-1] = 2*my @ (y-.5)
    return M, K, q


def compare(nx, ny, h, lead=0., threshold=.45, shield=False):
    M, K, q = system(nx, ny, h, lead, shield)
    rate, v = eigh(K, M)
    d = v[-1]*(q @ v)
    rise = d*(-np.expm1(-.1*rate)/rate)
    switch = float(rise.sum())
    cool = float(rise @ np.exp(-.1*rate))
    alarms = [_coverage(rate, slope, initial, .1, threshold, 1.e-9, allowance_K=1.e-10)
              for slope, initial in ((d, 0.), (-rate*rise, switch))]
    return dict(shield=shield, nx=nx, ny=ny, h_W_m2K=h, lead_W_K=lead, threshold_rise_K=threshold,
                switch_rise_K=switch, final_rise_K=cool, alarms=alarms,
                hot_s=np.sum([a["duration_s"] for a in alarms], axis=0).tolist())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, nargs="+", default=[4, 8])
    p.add_argument("--ny", type=int, nargs="+", default=[8, 10, 16, 20])
    p.add_argument("--h", type=float, nargs="+", default=[1000., 10000.])
    p.add_argument("--lead", type=float, default=0.)
    p.add_argument("--shield", action="store_true")
    a = p.parse_args()
    for nx in a.nx:
        for ny in a.ny:
            for h in a.h:
                print(json.dumps(compare(nx, ny, h, a.lead, shield=a.shield), allow_nan=False), flush=True)
