"""Can the same probe hide a change of sample spacing on several grids?"""
import argparse
import json

import numpy as np
from scipy.linalg import eigh_tridiagonal

from benchmarks.panel_layer_pulse import _gain, _project
from os_physics.thermometer import readout


def _axis(n, fixed):
    # Half cell to the bath, no flux at the opposite face.
    diagonal = np.full(n, 2.)
    diagonal[0] = 3. if fixed else 1.
    diagonal[-1] = 1.
    rates, modes = eigh_tridiagonal(diagonal, -np.ones(n-1))
    return (.1*n**2)*rates, modes


def _weights(n, lo, hi):
    nodes = np.arange(n+1)/n
    return np.diff(np.clip(nodes, lo, hi))/(hi-lo)


def _smooth(denominator):
    rows = [_project(1/denominator, f/denominator, 4096, 256, lambda lam: _gain(.1*lam))
            for f in (1., .5)]
    return np.array([[row["rise_K"], row["radius_K"]] for row in rows])


def spectrum(nx, ny, denominator):
    if min(nx, ny) < 2 or denominator < 1 or nx % denominator:
        raise ValueError("align source and use at least two cells per axis")
    x, X = _axis(nx, True)
    y, Y = _axis(ny, False)
    rate = y[:, None]+x
    depth = 1/denominator
    strip = _weights(ny, .55, .95)
    flux = 2e4*((np.arange(ny)+.5)/ny-.5)
    # Source divided by volumetric heat capacity, then projected on both axes.
    lateral = (Y.T@flux)*(Y.T@strip)
    axial = X[-(nx//denominator):].sum(axis=0)/(.01*depth*1e6)
    steady = lateral[:, None]*axial/rate
    zones = np.array([steady*(X.T@_weights(nx, lo, hi))
                      for lo, hi in ((1-depth, 1-.5*depth), (1-.5*depth, 1.))])
    return rate, zones


def compare(nx, ny, denominator=16, steps=(4, 16)):
    if len(steps) != 2 or not 0 < steps[0] < steps[1]:
        raise ValueError("use increasing step counts")
    rate, zones = spectrum(nx, ny, denominator)
    depth = 1/denominator
    memory = .001*(np.exp(-9)-np.exp(-11))/2
    grid = (zones*_gain(rate)).sum(axis=(1, 2))+memory

    def sample(n):
        times = np.linspace(0., .2, 2*n+1)
        heat = -np.expm1(-rate*.1)
        state = np.array([(zones*(-np.expm1(-rate*t) if t <= .1 else
                                 heat*np.exp(-rate*(t-.1)))).sum(axis=(1, 2)) for t in times])
        return np.array([readout(times, 300.+series, source="strip", tau_s=.01,
                                 windows_s=[[.09, .11]], initial_K=300.001)["windows"][0]["mean_K"]
                         for series in state.T])-300.

    a, b = map(sample, steps)
    change = b-a
    out = dict(nx=nx, ny=ny, depth_m=.01*depth, steps=list(steps), grid_K=grid.tolist(),
               first_K=a.tolist(), second_K=b.tolist(), change_uK=(1e6*change).tolist())
    smooth = _smooth(denominator)
    out.update(smooth_K=(smooth[:, 0]+memory).tolist(), smooth_radius_K=smooth[:, 1].tolist())
    if change[0] == change[1]:
        return dict(out, status="constant")
    w = change[0]/(change[0]-change[1])
    if not 0 <= w <= 1:
        return dict(out, status="outside")
    return dict(out, status="isolated", outer=w)


def common(rows, tolerance_uK):
    """Intersect affine change bands and evaluate one common interior weight."""
    if not rows or not 0 <= tolerance_uK < np.inf:
        raise ValueError("require grids and finite nonnegative tolerance")
    lo, hi = 0., 1.
    for row in rows:
        if any(row[k] != rows[0][k] for k in ("depth_m", "steps")):
            raise ValueError("keep steps and depth fixed")
        a, b = row["change_uK"]
        if a == b:
            if abs(a) > tolerance_uK:
                return None
            continue
        left, right = sorted((a+s*tolerance_uK)/(a-b) for s in (-1, 1))
        lo, hi = max(left, lo), min(right, hi)
        if lo > hi:
            return None
    w = (lo+hi)/2
    weights = np.array([1-w, w])
    boxes = np.array([2*(1-w), 2*w-1])
    checks = []
    for row in rows:
        value = weights@row["first_K"]
        checks.append(dict(nx=row["nx"], ny=row["ny"], change_uK=weights@row["change_uK"],
                           sampling_uK=1e6*(value-weights@row["grid_K"]),
                           total_uK=1e6*(value-boxes@row["smooth_K"]),
                           radius_uK=1e6*(abs(boxes)@row["smooth_radius_K"])))
    return dict(range=[lo, hi], outer=w, checks=checks)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, nargs="+", default=[64, 128, 256])
    p.add_argument("--ny", type=int, nargs="+", default=[20, 40])
    p.add_argument("--denominator", type=int, default=16)
    p.add_argument("--steps", type=int, nargs=2, default=[4, 16])
    p.add_argument("--tolerance-uK", type=float, default=1.)
    a = p.parse_args()
    rows = [compare(x, y, a.denominator, a.steps) for x in a.nx for y in a.ny]
    print(json.dumps(dict(rows=rows, tolerance_uK=a.tolerance_uK,
                          common=common(rows, a.tolerance_uK)), allow_nan=False))
