"""Finite-duration shutter averages of filtered Q2 readings under clock errors."""
import argparse
import json
from fractions import Fraction

import numpy as np
from scipy.linalg import eigh

from .base_critical import support
from .base_factor import Elastic, _weights, real
from .base_gate_rate import follow_rate, gate_ends, reference_gates
from .base_hex import _trace, assemble
from .base_matrix import taylor
from .base_rates import bound
from .base_sync import _propagate
from .base_time_bound import account_time, discrepancy


def average(knots, integral, width_s, *, shift_s=0.):
    """Translate both ends of a fixed-duration physical gate with its center."""
    if not 0 < width_s < knots[-1]-knots[0]:
        raise ValueError("need a positive shutter width shorter than the history")
    half = width_s/2
    a, b = knots[0]+half, knots[-1]-half
    steps = np.unique(np.r_[knots-half, knots+half])
    if half < 8*np.spacing(knots[-1]):
        raise ValueError("shutter too short for floating point endpoints")

    def trace(t):
        t = np.asarray(t, float)+shift_s
        if not np.all((a <= t) & (t <= b)):
            raise ValueError("shutter extends beyond history")
        return (integral(t+half)-integral(t-half))/width_s

    return steps[(steps >= a) & (steps <= b)]-shift_s, trace


def gate_modes(square, projection, force, times, samples, damping, tau, width_s):
    """Gate means and a uniform eighth derivative bound between shifted corners."""
    if not 0 < width_s < np.inf:
        raise ValueError("need a positive finite gate width")
    ends = np.r_[np.asarray(samples)-width_s/2, np.asarray(samples)+width_s/2]
    if not np.all((ends >= times[0]) & (ends <= times[-1])):
        raise ValueError("modal gate extends beyond history")
    primitive, eighth = _propagate(square, projection, force, times, ends, damping,
                                   tau, True, integrate=True)
    start, stop = np.split(primitive, 2)
    # Each endpoint stays on one ramp per translated panel. The global
    # maximum applies on either ramp, even if the gate crosses a corner.
    return (stop-start)/width_s, np.full_like(eighth, 2*eighth.max()/width_s)


def partition(histories, widths, guard_rad_s, bins, ppm, *, first_bins=1):
    """Refine a common rate without losing the feasible center polygon."""
    if not 0 < ppm < 1e6:
        raise ValueError("need a positive ppm limit and monotone clock")
    if any(type(n) is not int or n < 1 for n in (bins, first_bins)):
        raise ValueError("need positive bin counts")
    # Clip in exact rational arithmetic to avoid inventing slivers when
    # a synchronization edge hits a grid vertex (e.g. six by six).
    limit = Fraction(float(ppm))
    rows = []
    for i, j in np.ndindex(bins, first_bins):
        left = limit*(2*j-first_bins)/first_bins
        right = left+2*limit/first_bins
        low = max(limit*(2*i-bins)/bins, -limit-right/2)
        high = min(limit*(2*i+2-bins)/bins, limit-left/2)
        # A cell touching only along its boundary is covered by its neighbor.
        if high <= low:
            continue
        initial = float(left), float(right)
        middle = float(low), float(high)
        mid, shift, _, _ = reference_gates(widths, ppm, middle, initial)
        (a, first), (b, second) = [average(*history, w, shift_s=s)
                                    for history, w, s in zip(histories, mid, shift, strict=True)]
        knots = np.r_[a[a < .0105], .0105, b[b > .0105]]
        fixed = bound(knots, first, second=second, ppm=limit, middle_ppm=(low, high),
                      include_axes=True, first_ppm=(left, right))
        row = follow_rate(fixed, histories, widths, guard_rad_s, rate_interval=middle,
                          cross=True, first_ppm=initial)
        row["first_ppm"] = list(initial)
        row["middle_ppm"] = list(middle)
        for name in ("minimum", "maximum"):
            for key in ("offset_s", "rates_ppm", "samples_s"):
                row[name][key] = fixed[name][key]
        row["axes"] = fixed["axes"]
        row["narrow_edges"] = fixed["narrow_edges"]
        for index, (axis, channel, (_, integral), width) in enumerate(zip(
                row["axes"], row["channels"], histories, widths, strict=True)):
            axis["fixed_three_offsets_rad"] = axis.pop("three_offsets_rad")
            dw = channel["allowance_rad"]
            for key in ("minimum", "maximum"):
                point = axis[key]
                t = point["sample_s"]
                pair = gate_ends(index, t, width, point["rates_ppm"])
                point["endpoints_s"] = pair.tolist()
                w = pair[1]-pair[0]
                a, b = integral(pair)
                lo, hi = point["range_rad"]
                point.update(range_rad=[lo-dw, hi+dw], witness_rad=float((b-a)/w), width_s=w)
        rows.append(row)
    result = dict(rows=rows)
    for key, op in (("minimum", min), ("maximum", max)):
        ends = [op(r[key]["range_rad"][i] for r in rows) for i in (0, 1)]
        witness = op(range(len(rows)), key=lambda i: rows[i][key]["witness_rad"])
        result[key] = dict(range_rad=ends, witness_index=witness)
        # Independent clocks can realize any pair of per-axis schedules.
        # Optimize separately to cover the Cartesian product in linear work.
        opposite = "minimum" if key == "maximum" else "maximum"
        other = min if op is max else max
        first = [r["axes"][0][key] for r in rows]
        second = [r["axes"][1][opposite] for r in rows]
        bounds = [op(a["range_rad"][i] for a in first)
                  - other(b["range_rad"][1-i] for b in second) for i in (0, 1)]
        i = op(range(len(rows)), key=lambda j: first[j]["witness_rad"])
        j = other(range(len(rows)), key=lambda j: second[j]["witness_rad"])
        result[key].update(independent_range_rad=bounds, independent_witness_indices=[i, j],
                           independent_witness_rad=first[i]["witness_rad"]-second[j]["witness_rad"])
    return result


def endpoint_time(history, centers, width, ppm, times, modal, guard_rad):
    """Compare both integrated traces divided by the least physical duration."""
    knots, primitive = history
    epsilon = ppm*1e-6
    minimum = width*(1-epsilon)
    if not 0 < minimum <= width < np.inf:
        raise ValueError("need positive gate and monotone clock")
    windows = []
    for sign in (-1, 1):
        # Each half-gate is stretched by a weighted average of admissible
        # rates even when the opening or closing crosses a clock break.
        start = min(centers)+width*(sign-epsilon)/2
        stop = max(centers)+width*(sign+epsilon)/2
        if not knots[0] <= start < stop <= knots[-1]:
            raise ValueError("endpoint window exceeds history")
        cuts = np.unique(np.r_[knots, times, start, stop])
        cuts = cuts[(cuts >= start) & (cuts <= stop)]

        def reference(t):
            values, bounds = modal(t)
            return values/minimum, bounds[np.searchsorted(times[1:], cuts[1:])]/minimum

        windows.append(discrepancy(cuts, lambda t: primitive(t)/minimum, reference, guard_rad))
    return dict(minimum_width_s=minimum, endpoints=windows,
                bound_rad=sum(w["bound_rad"] for w in windows))


def adjust_rate_time(report, channels):
    allowance = sum(row["bound_rad"] for row in channels)
    report.update(time_bound_rad=allowance, time_channels=channels)
    for name in ("minimum", "maximum"):
        for prefix in ("", "independent_"):
            a, b = report[name][prefix+"range_rad"]
            report[name][prefix+"time_adjusted_rad"] = [a-allowance, b+allowance]


def study(divisions=2, transverse=None, widths_s=(.00025, .00025), time_guard_rad=None,
          rate_guard_rad_s=None, rate_bins=1, first_bins=1):
    widths = np.asarray(widths_s, float)
    if widths.shape != (2,) or not np.all((widths > 0) & (widths < .010)):
        raise ValueError("need two positive physical durations under 10 ms")
    if (any(type(n) is not int or n < 1 for n in (rate_bins, first_bins))
            or (max(rate_bins, first_bins) > 1 and rate_guard_rad_s is None)):
        raise ValueError("need positive rate bins and a guard for rate refinement")
    boxes = dict(first=(.08, .1, .075, .095), second=(-.01, .01, .075, .095))
    sensors, weights = _weights(divisions, boxes, {"second"}, transverse=transverse)
    _, _, times, drive, tau = support(1)
    damping = 216.83874299135
    traces, chords, histories = [], [], []
    for i, box in enumerate(boxes.values()):
        m, k, load, w, _ = assemble(divisions, transverse=transverse, bounds_m=box,
                                    allow_partial=i == 1)
        chords.append(w)
        knots, integral = _trace(m, k, load, w, times, drive, damping, tau, integrate=True)
        histories.append((knots, integral))
        traces.append(average(knots, integral, widths[i]))
    (a, first), (b, second) = traces
    # Only the center windows must be disjoint. Each translated integral
    # covers its full gate, even when it straddles a drive slope change.
    knots = np.r_[a[a < .0105], .0105, b[b > .0105]]
    result = bound(knots, first, second=second)
    if rate_guard_rad_s is not None:
        result["rate_gates"] = follow_rate(result, histories, widths, rate_guard_rad_s, cross=True)
        if max(rate_bins, first_bins) > 1:
            result["rate_partition"] = partition(histories, widths, rate_guard_rad_s,
                                                  rate_bins, result["ppm"], first_bins=first_bins)
    if time_guard_rad is not None:
        square, modes = eigh(k.toarray(), m.toarray())
        if square[0] <= 0:
            raise ValueError("check clamping")
        force = -drive @ load.T @ modes

        def reference(i):
            projection = chords[i] @ modes
            return lambda t: gate_modes(square, projection, force, times, t, damping, tau, widths[i])

        windows, allowance = account_time(result, knots, times, first, reference(0),
                                         time_guard_rad, second=(second, reference(1)))
        result.update(windows=windows, time_bound_rad=allowance, time_guard_rad=time_guard_rad)
        if rate_guard_rad_s is not None:
            channels = []
            for i, centers in enumerate(np.array(result["vertices_s"]).T):
                projection = chords[i] @ modes

                def modal(t):
                    return _propagate(square, projection, force, times, t, damping,
                                      tau, True, integrate=True)

                channels.append(endpoint_time(histories[i], centers, widths[i], result["ppm"],
                                              times, modal, time_guard_rad))
            adjust_rate_time(result["rate_gates"], channels)
            if max(rate_bins, first_bins) > 1:
                adjust_rate_time(result["rate_partition"], channels)
    keys = ("minimum", "maximum")
    pairs = np.array([[.0065, .0145]] + [result[k][p+"samples_s"]
                     for k in keys for p in ("", "independent_")])
    ends = np.stack((pairs-widths/2, pairs+widths/2))
    action = Elastic(divisions, transverse=transverse)
    areas = taylor(action, action.base, weights, times, drive, damping, tau,
                   ends.ravel(), .00005, 32, integrate=True).reshape(2, len(pairs), 2, 2)
    if np.finfo(real).nmant <= 52 or not np.isfinite(areas).all():
        raise ArithmeticError("need finite extended precision propagation")
    readings = np.diagonal(areas[1]-areas[0], axis1=1, axis2=2)/widths
    difference = readings[:, 0]-readings[:, 1]
    for i, key in enumerate(keys):
        result[key]["taylor_rad"] = float(difference[2*i+1])
        result[key]["independent_taylor_rad"] = float(difference[2*i+2])
    ny, nz = (divisions, divisions) if transverse is None else transverse
    return dict(cells=[2*divisions, ny, nz], sensors=sensors, widths_s=widths.tolist(),
                nominal_rad=float(difference[0]), **result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=2)
    parser.add_argument("--transverse", type=int, nargs=2)
    parser.add_argument("--time-guard-rad", type=float)
    parser.add_argument("--first-bins", type=int, default=1)
    parser.add_argument("--rate-bins", type=int, default=1)
    parser.add_argument("--rate-guard-rad-s", type=float)
    parser.add_argument("--widths-s", type=float, nargs=2, default=[.00025, .00025])
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
