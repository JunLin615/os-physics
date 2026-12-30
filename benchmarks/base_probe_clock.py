"""Bound a displacement-log clock continuum at each sampled probe lag."""
import argparse
import json

import numpy as np

from os_physics.project import run
from os_physics.sensor_log import _samples
from .base_probe_gain import intersect
from .base_probes import request


def log_panels(windows, log, offsets):
    """Bernstein means over offsets split wherever an exposure end meets a sample."""
    spec = dict(log, clock_offset_s=0.)
    scale = spec.pop("m_per_unit")
    limit = spec.pop("max_gap_s", None)
    raw, t, z = _samples(scale=scale, max_gap_s=limit, **spec)
    if limit is not None and np.any(np.diff(raw[:, 0])*spec["seconds_per_tick"] > limit):
        raise ValueError("log contains a gap above the study limit")
    a, b = offsets
    if not -np.inf < a < b < np.inf:
        raise ValueError("supply an increasing offset range")
    lo = max(a, windows[:, 1].max()-t[-1])
    hi = min(b, windows[:, 0].min()-t[0])
    if lo > hi:
        return None, []
    cuts = (windows[:, :, None]-t).ravel()
    cuts = np.r_[lo, np.unique(cuts[(cuts > lo) & (cuts < hi)]), hi]

    def mean(x, y):
        points = np.r_[x, t[(t > x) & (t < y)], y]
        values = np.interp(points, t, z)
        return np.diff(points) @ (values[1:]+values[:-1])/(2*(y-x))

    panels = []
    for low, high in zip(cuts, cuts[1:]):
        coeff = []
        for start, stop in windows:
            x, y = start-low, stop-low
            first = mean(x, y)
            derivative = (np.interp(x, t, z)-np.interp(y, t, z))/(stop-start)
            coeff.append([first, first+(high-low)*derivative/2, mean(start-high, stop-high)])
        panels.append((float(low), float(high), np.array(coeff)))
    return [float(lo), float(hi)], panels


def refine(low, high, coeff, nominal, gain, tolerances, depth, guard):
    """Retain both a necessary gain interval and a sufficient common-gain interval."""
    possible = common = gain
    guards = np.broadcast_to(guard, (len(coeff),))
    for controls, prediction, tolerance, error in zip(coeff, nominal, tolerances, guards, strict=True):
        center = (controls.max()+controls.min())/2
        radius = (controls.max()-controls.min())/2+error
        possible = intersect(possible, prediction, center, tolerance+radius)
        if common is not None:
            common = (intersect(common, prediction, center, tolerance-radius)
                      if radius <= tolerance else None)
        if possible is None:
            common = None
            break
    mid = (low+high)/2
    if possible is not None and common is None and depth and low < mid < high:
        a, b, c = coeff.T
        d, e = (a+b)/2, (b+c)/2
        f = (d+e)/2
        args = nominal, gain, tolerances, depth-1, guard
        yield from refine(low, mid, np.column_stack((a, d, f)), *args)
        yield from refine(mid, high, np.column_stack((f, e, c)), *args)
    else:
        status = "excluded" if possible is None else "unresolved" if common is None else "compatible"
        yield dict(offsets_s=[low, high], status=status, possible_gain=possible, common_gain=common)


def study(taus_s, offsets_s, gain, tolerances_m, depth, guard_m):
    if (not 0 < gain[0] <= gain[1] < np.inf or not all(0 <= x < np.inf for x in tolerances_m)
            or not 0 <= guard_m < np.inf or type(depth) is not int or not 0 <= depth <= 20):
        raise ValueError("check positive gain, tolerances, guard and depth")
    case = request()
    probe = case["relative_probes"]["side"]
    coverage, panels = log_panels(np.array(probe["windows_s"]), probe.pop("log"), offsets_s)
    rows = []
    for tau in taus_s:
        probe["readout"] = dict(tau_s=tau, initial_m=0.)
        response = run(case, "base_history")["relative_probes"]["side"]
        branches = []
        for point in response["candidates"]:
            values = point["predicted_m"]
            cells = [cell for panel in panels for cell in refine(
                *panel, values, gain, tolerances_m, depth, guard_m)]
            branches.append(dict(vertices=point["vertices"], nominal_m=values, cells=cells))
        rows.append(dict(tau_s=tau, candidates=branches))
    return dict(offsets_s=offsets_s, covered_offsets_s=coverage, gain=gain,
                tolerances_m=tolerances_m, depth=depth, guard_m=guard_m, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taus-s", type=float, nargs="+", default=[.001, .003, .005, .010])
    parser.add_argument("--offsets-s", type=float, nargs=2, default=[-.001, .003])
    parser.add_argument("--gain", type=float, nargs=2, default=[.95, 1.05])
    parser.add_argument("--tolerances-m", type=float, nargs=2, default=[.5e-6, 3e-6])
    parser.add_argument("--guard-m", type=float, default=1e-14)
    parser.add_argument("--depth", type=int, default=12)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
