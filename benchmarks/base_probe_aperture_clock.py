"""Shared affine time error for adjacent binary64 exposure labels."""
from fractions import Fraction as Q
from functools import partial
import json

import numpy as np

from .base_probe_aperture_path import ritz
from .base_probe_cubic import shift
from .base_probe_gate_holdout import request
from .base_sync import _propagate


def envelope(square, row, force, decay, times, tau, labels, *, divisions=1):
    # For the filtered displacement y, y'' = (q' - y') / tau.
    # Bound q' and y' by oscillator energy for the differentiated drive.
    variation = abs(force[0])+abs(np.diff(force, axis=0)).sum(axis=0)
    curvature = abs(row) @ (variation*np.minimum(1., 2/(tau*np.sqrt(square))))
    # Integrate any shifted exposure by averaging its linear interpolation
    # in the common label coordinate. The residual is bounded by Y'' h²/8.
    if type(divisions) is not int or divisions < 1:
        raise ValueError("positive offset division count required")
    offsets = [Q(i, 50000*divisions) for i in range(divisions+1)]
    pairs = [(a, b, start, end) for start, end in zip(offsets, offsets[1:])
             for a, b in labels]
    nodes = []
    for a, b, start, end in pairs:
        lo = float(Q(a)*Q(9999, 10000)+start)
        hi = float(Q(b)*Q(10001, 10000)+end)
        nodes.extend([np.nextafter(lo, -np.inf), np.nextafter(hi, np.inf)])
    if min(nodes) < times[0] or max(nodes) > times[-1]:
        raise ValueError("clock image outside the drive")
    y = _propagate(square, row, force, times, np.array(nodes), decay, tau, False)
    lines = []
    for i, (a, b, start, end) in enumerate(pairs):
        x0, x1 = nodes[2*i:2*i+2]
        slope = (y[2*i+1]-y[2*i])/(x1-x0)
        mid = (Q(a)+Q(b))/2
        center = y[2*i]+slope*float(mid+(start+end)/2-Q(x0))
        lines.append([center, slope*1e-5/divisions, slope*float(mid)*1e-4, curvature*(x1-x0)**2/8])
    return np.array(lines)*1e12


def compare(lines):
    remainder = lines[:, -1]

    def interval(values):
        c, o, r, e = values
        radius = abs(o)+abs(r)+e
        return [float(c-radius), float(c+radius)]
    delta = lines[1]-lines[0]
    delta[-1] = remainder.sum()
    a, b = map(interval, lines)
    return dict(affine_pm=lines.tolist(), gates_pm=[a, b],
                shared_pm=interval(delta), independent_pm=[b[0]-a[1], b[1]-a[0]])


def study(k, assembly, divisions=8):
    data = request(False)
    probe = data["relative_probes"]["side"]
    modes, = assembly(k, data, probe)
    lines = envelope(*modes, data["times_s"], probe["readout"]["tau_s"],
                     probe["windows_s"][-2:], divisions=divisions)
    cells = [compare(block) for block in lines.reshape(divisions, 2, 4)]
    intervals = np.array([cell["gates_pm"] for cell in cells])
    low, high = intervals[:, :, 0].min(axis=0), intervals[:, :, 1].max(axis=0)
    return dict(modes=len(modes[0]), cells=cells, gates_pm=np.column_stack((low, high)).tolist(),
                shared_pm=[min(c["shared_pm"][0] for c in cells),
                           max(c["shared_pm"][1] for c in cells)],
                independent_pm=[low[1]-high[0], high[1]-low[0]])


if __name__ == "__main__":
    for name, k, assembly in (("Q3_1", 1, partial(shift, order=3)),
                              ("Q3_2", 2, partial(shift, order=3)),
                              ("Ritz3", 3, ritz), ("Ritz4", 4, ritz)):
        print(json.dumps(dict(space=name, **study(k, assembly)), allow_nan=False), flush=True)
