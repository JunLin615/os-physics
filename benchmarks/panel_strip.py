"""An independent continuum surface thermometer for the signed pad pulse."""
import argparse
import json
from math import exp, pi

import numpy as np

from os_physics.project import run
from .panel_alarm import case


def step(time_s, strip, *, length_m=.01, conductivity_W_mK=10., capacity_J_m3K=1e6,
         gradient_W_m3=2e6, mean_W_m2=0., modes=64):
    """Average surface rise and absolute series-tail allowance for a flux step.

    The square x,y section has width L. Clamp x=0 at the initial temperature,
    insulate both y boundaries, impose q=mean+gradient*(y-L/2) at x=L.
    The sensor spans fractional y coordinates in strip and the full depth.
    """
    lo, hi = strip
    L, k, c, g = length_m, conductivity_W_mK, capacity_J_m3K, gradient_W_m3
    if (not 0 <= lo < hi <= 1 or not 0 <= time_s < np.inf
            or type(modes) is not int or modes < 1 or min(L, k, c) <= 0
            or not np.isfinite([L, k, c, g, mean_W_m2]).all()):
        raise ValueError("check strip, time, material and mode count")
    if time_s == 0:
        return 0., 0.
    beta = pi**2*k*time_s/(c*L**2)
    m = np.arange(1., modes+1, 2.)
    y = pi*m
    sensor = (np.sin(y*hi)-np.sin(y*lo))/(y*(hi-lo))
    flux = np.r_[mean_W_m2, -4*g*L*sensor/y**2]
    # Steady surface impedance sums all axial modes. Subtract the
    # remaining homogeneous decay with half-integer axial frequencies.
    steady = L/k*np.r_[1., np.tanh(y)/y]
    square = np.r_[0., m*m][:, None]+(np.arange(modes)+.5)**2
    decay = 2*L/(k*pi**2)*np.sum(np.exp(-beta*square)/square, axis=1)
    rise = flux @ (steady-decay)
    axial = exp(-beta*(modes+.5)**2)*(abs(flux) @ steady)
    transverse = 8*abs(g)*L**2/(3*k*pi**4*(hi-lo)*modes**3)
    return float(rise), float(axial+transverse)


def thermometer(strip):
    """A sensor in bench coordinates, outward toward positive x."""
    lo, hi = strip
    if not 0 <= lo < hi <= 1:
        raise ValueError("expected ordered strip fractions")
    xyz = [[.01, y*.01, z] for y in (lo, hi) for z in (0., .01)]
    return dict(nodes_m=xyz, faces=[[0, 2, 3], [0, 3, 1]])


def duration(strip, threshold_K, modes):
    """Bound time above a positive rise during the 100 ms on/off sequence."""
    if not .5 <= strip[0] < strip[1] <= 1 or not 0 < threshold_K < np.inf:
        raise ValueError("use a hot-side strip and positive threshold rise")

    def crossing(start, heating):
        lo, hi = start, start+.1
        for _ in range(40):
            t = (lo+hi)/2
            rise, err = step(t, strip, modes=modes)
            if not heating:
                past, radius = step(t-start, strip, modes=modes)
                rise -= past
                err += radius
            if abs(rise-threshold_K) <= err:
                break
            if (rise < threshold_K) == heating:
                lo = t
            else:
                hi = t
        return lo, hi

    a, b = crossing(0., True)
    c, d = crossing(.1, False)
    return [c-b, d-a]


def compare(n, mirror, strip=(.55, .95), modes=64, **grid):
    data = case(n, mirror, **grid)
    data["pulse"]["sensor"] = thermometer(strip)
    data["pulse"]["alarm"]["threshold_K"] = 300.5
    result = run(data, "import_loads")
    rows = []
    for i, time in enumerate(data["pulse"]["times_s"][1:], 1):
        first, a = step(time, strip, modes=modes)
        off, b = step(time-.1, strip, modes=modes)
        row = dict(time_s=time, continuum_K=first-off, tail_K=a+b)
        for name, series in result["continuous"].items():
            row[name+"_K"] = series["observation"][i-1]["end_K"]-300
        rows.append(row)
    hot = {key: np.sum([r["alarm"]["duration_s"] for r in result["continuous"][key]["observation"]],
                       axis=0).tolist() for key in ("lumped", "consistent")}
    if strip[0] >= .5:
        hot["continuum"] = duration(strip, .5, modes)
    return dict(n=n, mirror=mirror, strip=strip, modes=modes, rise=rows, hot_s=hot, **grid)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--strip", type=float, nargs=2, default=[.55, .95])
    parser.add_argument("--divisions", type=int, nargs="+", default=[1, 2, 4])
    parser.add_argument("--modes", type=int, default=64)
    args = parser.parse_args()
    for n in args.divisions:
        for mirror in ([False, True] if n % 2 == 0 else [False]):
            print(json.dumps(compare(n, mirror, args.strip, args.modes), allow_nan=False), flush=True)
