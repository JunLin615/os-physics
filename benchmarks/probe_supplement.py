"""Separate two calibrated slow lags with one more reading on the same run."""
import argparse
from fractions import Fraction as F
from itertools import combinations
import json
import math

from os_physics.panel_partition import _range
from os_physics.probe_step import _window_shapes
from .probe_lag_box import request


def vertices(data, shapes, error):
    """Outer polygon in positive amplitude and baseline, using interval shapes."""
    planes = [(-F(1), F(0), F(0))]
    for obs, (a, b) in zip(data, shapes, strict=True):
        planes.extend(((F(a), F(1), F(obs)+F(error)), (-F(b), -F(1), F(error)-F(obs))))
    corners = set()
    for (a, b, c), (d, e, f) in combinations(planes, 2):
        det = a*e-b*d
        if det:
            x, y = (c*e-b*f)/det, (a*f-c*d)/det
            if all(u*x+v*y <= w for u, v, w in planes):
                corners.add((x, y))
    # A positive gap between some shape intervals bounds the amplitude.
    if not corners or max(a for a, _ in shapes) <= min(b for _, b in shapes):
        raise ValueError("need nonempty bounded calibration polygon")
    return sorted(corners)


def candidate(run, scale, starts, width):
    primary = request()
    source = primary["options"]["companions"][0] if run else primary
    opts = source if run else source["options"]
    record = source["record"]
    def shapes(windows):
        return _window_shapes(windows, .003, .001, .75, opts["rise_s"],
                              opts["initial_fractions"], opts.get("pulse_s"),
                              [[1., 1.], [scale, scale]])[0]

    corners = vertices(record["samples_K"], shapes(record["windows_s"]), record["error_K"])
    windows = [[[t, t], [width, width]] for t in starts]
    outputs = []
    for a, b in shapes(windows):
        outputs.append((min(x*F(a)+y for x, y in corners),
                        max(x*F(b)+y for x, y in corners)))
    return outputs


def study(run=1, width=.00025, error=.0001, starts=None):
    if run not in (0, 1) or not 0 <= width < math.inf or not 0 <= error < math.inf:
        raise ValueError("check run, exposure and error")
    if starts is None:
        starts = [i*.0005 for i in range(-2, 61)]
    if not starts:
        raise ValueError("need a candidate start")
    left, right = [candidate(run, scale, starts, width) for scale in (.9990625, 1.0009375)]
    rows = []
    for t, (a, b), (c, d) in zip(starts, left, right, strict=True):
        gap = max(c-b, a-d)-2*F(error)
        rows.append(dict(start_s=t, lower_scale_K=_range([a, b]), upper_scale_K=_range([c, d]),
                         gap_K=_range([gap]), separated=gap > 0))
    return dict(run=run, width_s=width, error_K=error,
                best=max(rows, key=lambda row: row["gap_K"][0]), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=int, choices=[0, 1], default=1)
    parser.add_argument("--width", type=float, default=.00025)
    parser.add_argument("--error", type=float, default=.0001)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
