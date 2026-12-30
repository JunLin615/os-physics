"""Compare three internal cubic knots at fixed mass, drive and dimension."""
from functools import partial
import json

import numpy as np
from scipy.interpolate import BSpline

from .base_probe_aperture_vertical import check, controls
from .base_probe_cubic import aperture, weights
from .base_probe_gate_holdout import request
from .base_probe_ritz import forms
from .base_probe_witness import CASES
from .bow_piecewise import line


def basis(knots):
    if (len(knots) != 3 or not all(0 < k < 100 for k in knots)
            or list(knots) != sorted(knots)):
        raise ValueError("three nondecreasing internal z knots in mm required")
    return BSpline([0.]*4+list(knots)+[100.]*4, np.eye(7), 3, extrapolate=False)


def thickness(spline):
    """Four Gauss nodes per nonempty knot span, derivatives in inverse metres."""
    x, w = np.polynomial.legendre.leggauss(4)
    breaks = np.unique(spline.t)
    h = np.diff(breaks)[:, None]
    z = (breaks[:-1, None]+h*(1+x)/2).ravel()
    return spline(z), 1000*spline(z, 1), (w*h/2000).ravel()


def assemble(spline):
    data = []
    for i, (count, length) in enumerate(((4, .2), (2, .1))):
        _, w, v, d = line(count, length, 3, 3)
        if i == 0:
            v, d = v[:, 1:], d[:, 1:]
        data.append((v, d, w*length))
    data.append(thickness(spline))
    return forms(data, [w @ v for v, _, w in data])


def tip(spline, axis, vertex, width):
    y, z = vertex
    if not 0 <= z-width/2 <= z+width/2 <= 100:
        raise ValueError("footprint must be on the tip")
    x = np.zeros(12)
    x[-1] = 1.
    avg = spline.integrate(z-width/2, z+width/2)/width if width else spline(z)
    return np.kron(axis, np.kron(x, np.kron(weights(2, 3, y, width), avg)))


def crossings(pieces):
    """Count a possible root at a shared edge only once under strict monotonicity."""
    groups = []
    for row in pieces:
        interval = row["possible_mm"]
        if interval is not None:
            if not groups or groups[-1][-1]["possible_mm"][1] != interval[0]:
                groups.append([])
            groups[-1].append(row)
    result = []
    for group in groups:
        left, right = group[0]["left_pm"], group[-1]["right_pm"]
        slopes = [row["root_slope_pm_mm"] for row in group]
        increasing = left[1] < 0 < right[0] and all(a > 0 for a, b in slopes)
        decreasing = right[1] < 0 < left[0] and all(b < 0 for a, b in slopes)
        bounds = [group[0]["possible_mm"][0], group[-1]["possible_mm"][1]]
        result.append(dict(possible_mm=bounds, unique=increasing or decreasing))
    return result


def paths(knots):
    cuts = {-12., 12.}
    for knot in knots:
        for name in ("A", "B"):
            for offset in (-2, 0, 2):
                z = knot-CASES[name][1][1]-offset
                if -12 < z < 12:
                    cuts.add(z)
    bounds = sorted(cuts)
    return list(zip(bounds, bounds[1:]))


def study(knots, divisions=2):
    data = request(False)
    probe = data["relative_probes"]["side"]
    spline = basis(knots)
    segments = paths(knots)
    measure = partial(tip, spline, probe["axis"])
    modes, = aperture(data, assemble(spline), partial(controls, measure, 4, segments))
    out = check(data, probe, modes, segments, 4, divisions, "cubic spline", 2)
    return dict(out, knots_mm=knots, modes=len(modes[0]),
                crossings=[crossings(cell) for cell in out["cells"]])


if __name__ == "__main__":
    for knots in ((50, 50, 50), (25, 50, 50), (50, 50, 75), (25, 50, 75), (42, 50, 58)):
        print(json.dumps(study(knots), allow_nan=False), flush=True)
