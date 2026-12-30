"""Rational continuum enclosures of the staggered patch exposures."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np

from .base_probe_airy import reduction
from .base_probe_anisotropy import directional
from .base_probe_continuum_clock import sqrt_up
from .base_probe_continuum_residual import midpoint
from .base_probe_exact_residual import build, lag, lag_radius, readout, work
from .base_probe_fan import fan
from .base_probe_fan_relax import both
from .base_probe_rectangular import Average
from .base_probe_ritz_integrals import analytic
from .base_probe_weighted import compare
from .base_probe_staggered import ORIGINAL
from .base_probe_stress_fit import correction


def drive(t, pulse=ORIGINAL):
    times, drive_values = pulse.times, pulse.drive
    for a, b, start, end in zip(drive_values, drive_values[1:], times, times[1:]):
        x, y = Q(str(start)), Q(str(end))
        if x <= t <= y:
            return tuple(((y-t)*Q(str(u))+(t-x)*Q(str(v)))/(y-x) for u, v in zip(a, b))
    raise ValueError("drive ends at 40 ms")


class Window:
    """Bound lagged displacement error after a causal rectangular average."""

    def __init__(self, width, compliance):
        self.filters = [Average(width) for _ in range(6)]
        self.energy = Q(0)
        self.history = []
        self.compliance = compliance
        self.errors = [(Q(0), Q(0)) for _ in compliance]

    def push(self, body, elastic, h, subtract):
        fields = [f.push(v) for f, v in zip(self.filters, body+elastic, strict=True)]
        self.history.append(work(fields[:3], fields[3:], h, subtract, extra_z_Pa=480))
        self.energy += self.history[-1]
        for j, upper in enumerate(self.compliance):
            limit = sqrt_up(upper*self.energy*5000)
            self.errors[j], _ = lag(h, self.errors[j], limit, Q(0), Q(0))


def study(p=2, steps=1, count=4, *, average=False, fan_order=0, pulse=ORIGINAL, stress_order=None):
    times, _, windows, initial_nm = pulse

    def acceleration(t):
        return drive(t, pulse)

    if type(steps) is not int or steps < 1 or type(p) is not int or p < 2:
        raise ValueError("positive integral steps per ms and degree >= 2 required")
    h = Q(1, 1000*steps)
    ends = [int(Q(str(t))/h) for t in windows[:, 1]]
    if not np.array_equal(windows[:, 0], [0., *windows[:-1, 1]]) or any(
            end*h != Q(str(t)) for end, t in zip(ends, windows[:, 1])):
        raise ValueError("need contiguous aligned windows")
    if any((Q(str(t))/h).denominator != 1 for t in times):
        raise ValueError("step crosses a drive knot")

    mass, k, load, _ = analytic(p)
    k += 480*directional(p, 90.)
    acc = np.array([acceleration(i*h) for i in range(ends[-1]+1)], float).T
    _, velocity = midpoint(np.asarray(mass, float), np.asarray(k, float),
                           np.asarray(load[:, 1:], float), acc, 20., .0001, float(h))
    patch = readout(p)

    def project(vector, axis):
        start = (axis+1)*len(patch)
        return sum(a*b for a, b in zip(patch, vector[start:start+len(patch)], strict=True))

    if type(fan_order) is not int or fan_order < 0:
        raise ValueError("nonnegative static projection order required")
    if fan_order:
        compliance = [upper for _, upper in both(count, fan_order)]
    else:
        compliance = [fan(count, component=c)[0] for c in "yz"]
    modes = 4 if average else 3
    subtract = (reduction(2, modes, coupled=True) if stress_order is None
                else correction(stress_order, modes))
    # Each width starts at time zero, including histories before the exposure.
    averages = {end: Window(end-a, compliance) for a, end in zip([0]+ends[:-1], ends)} if average else {}
    u = [Q(0)]*len(velocity)
    left = u.copy()
    accumulated = Q(0)
    states = [(Q(x, 10**9),)*2 for x in initial_nm]
    errors = [(Q(0),)*2 for _ in states]
    rows = []
    start = 0
    for end in ends:
        areas = [(Q(0),)*2 for _ in states]
        radii = [Q(0)]*2
        for i in range(start, end):
            right = [Q(round(float(x)*10**14), 10**14) for x in velocity[:, i+1]]
            for j in range(2):
                v = project(left, j)
                states[j], area = lag(h, states[j], project(u, j), v, (project(right, j)-v)/h)
                areas[j] = tuple(x+y for x, y in zip(areas[j], area))
            body, elastic = build(p, h, i, u, left, right, drive=acceleration, axes=(1, 2))
            accumulated += work(body, elastic, h, subtract, extra_z_Pa=480)
            for j, upper in enumerate(compliance):
                limit = sqrt_up(upper*accumulated*5000)
                errors[j], area = lag(h, errors[j], limit, Q(0), Q(0))
                radii[j] += area[1]
            for target, record in averages.items():
                if i < target:
                    record.push(body, elastic, h, subtract)
            left = right
        width = (end-start)*h
        lower = [(a-r)/width for (a, b), r in zip(areas, radii)]
        upper = [(b+r)/width for (a, b), r in zip(areas, radii)]
        rows.append(dict(end_s=str(end*h), cumulative_work_J_s=str(accumulated),
                         lower_m=list(map(str, lower)), upper_m=list(map(str, upper)),
                         approximate_trial_m=[float(a/width) for a, _ in areas],
                         approximate_radius_m=[float(r/width) for r in radii]))
        if average:
            record = averages[end]
            averaged = [b for a, b in record.errors]
            impulse = [lag_radius(c, record.energy) for c in compliance]
            best = [min(x/width, y, z) for x, y, z in zip(radii, averaged, impulse)]
            weighted = compare(compliance, record.history, h)
            winner = min(weighted, key=lambda r: Q(r["weighted_work_J_s"])*r["gain_per_s"])
            best = [min(a, Q(b)) for a, b in zip(best, winner["radius_m"])]
            rows[-1].update(weighted=weighted, selected_rate_per_s=winner["rate_per_s"],
                            averaged_work_J_s=str(record.energy),
                            impulse_radius_m=list(map(str, impulse)),
                            approximate_impulse_radius_m=list(map(float, impulse)),
                            averaged_radius_m=list(map(str, averaged)),
                            approximate_averaged_radius_m=list(map(float, averaged)),
                            best_lower_m=[str(a/width-r) for (a, _), r in zip(areas, best)],
                            best_upper_m=[str(b/width+r) for (_, b), r in zip(areas, best)])
        start = end
    return dict(stress_order=stress_order, p=p, steps_per_ms=steps, count=count, fan_order=fan_order, axes=["y", "z"],
                compliance_m_N=list(map(str, compliance)), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=int, default=2)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--count", type=int, default=4)
    parser.add_argument("--fan-order", type=int, default=0)
    parser.add_argument("--average", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
