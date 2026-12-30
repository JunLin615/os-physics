"""Enclose the maximum shared work over a continuous common trial delay."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_clock_flow import inherited_runs, retime
from .shoe_disjoint_flow import bounds
from .shoe_source_balance import balance
from .shoe_work_locations import controls, _inequalities, _polynomials, spans
from .shoe_work_overlap import _flow
from .shoe_work_rates import minimum
from .shoe_work_shared import _prepare


def _surface(p, q, start, stop, low, high, eps, window):
    # On the bounding rectangle, extrapolate polynomials only. Both
    # denominators are positive wherever the two pieces actually overlap.
    first = controls(p, start, stop)

    def at(d):
        return _inequalities(first, _polynomials(q, start-d, stop-d), eps, window)

    # Each time coefficient is quadratic in delay. Convert endpoint
    # and midpoint values to Bernstein controls in the second dimension.
    for a, b, c in zip(at(low), at((low+high)/2), at(high)):
        yield a, [2*y-(x+z)/2 for x, y, z in zip(a, b, c)], c


def _edge(p, q, low, high, eps, window, depth):
    total = Q()
    for x, y, u, v in p["rate"]:
        for a, b, w, z in q["rate"]:
            start, stop = max(x, a+low), min(y, b+high)
            if start >= stop:
                continue
            # At each reference time maximize the affine extension over
            # delays, even those taking trial time outside this panel.
            delay = low if z >= w else high

            def rate(t):
                return w+(z-w)*(t-a-delay)/(b-a)

            outer = [(start, stop, rate(start), rate(stop))]
            # An inequality can be relaxed to the pointwise largest
            # Bernstein coefficient in delay at each time control index.
            polys = [[max(col) for col in zip(*surface)]
                     for surface in _surface(p, q, start, stop, low, high, eps, window)]
            area = sum((minimum([(x, y, u, v)], outer, l, r)
                        for l, r, _ in spans(polys, start, stop, depth)), Q())
            total += min(area, (b-a)*(w+z)/2)
    return total


def sweep(left, right, tolerance, depth, lag_range, *, divisions=1, shift=0, knots=()):
    """Bracket max over one delay for all points, in leg durations."""
    low, high = map(Q, lag_range)
    if low > high or type(divisions) is not int or divisions < 1:
        raise ValueError("ordered lag interval and positive subdivision count required")
    interior = list(map(Q, knots))
    if any(not low < x < high for x in interior):
        raise ValueError("lag knots must be strictly inside the delay interval")
    eps, shift = Q(tolerance), Q(shift)
    window = shift-eps, shift+eps
    # At zero delay the four legs already share [0,1]. Trial times
    # therefore move by one quarter of the requested leg shift.
    left, right = list(left), list(right)
    runs = [[retime(row, 0, side) for row in rows] for side, rows in enumerate((left, right))]
    groups, _ = _prepare(*runs, eps, depth)
    for rows in groups.values():
        for row in rows.values():
            controls(row, *row["fraction"])

    def ceiling(l, r):
        total = Q()
        for rows in groups.values():
            graph = {}
            for i, p in rows.items():
                graph[(i, "sink") if i[0] else ("source", i)] = min(
                    p["energy"], minimum(p["rate"], p["rate"]))
                if not i[0]:
                    for j, q in rows.items():
                        if j[0]:
                            value = _edge(p, q, l/4, r/4, eps, window, depth)
                            if value:
                                graph[i, j] = value
            total += _flow(graph)[0]
        return _round(total)

    cuts = [low+(high-low)*i/divisions for i in range(divisions+1)]
    if interior:
        cuts = sorted(set(cuts+interior))
    cells = [dict(lag_legs=[str(l), str(r)], upper_J=ceiling(l, r))
             for l, r in zip(cuts, cuts[1:])]
    samples = []
    for d in sorted(set(cuts+[(a+b)/2 for a, b in zip(cuts, cuts[1:])])):
        trial = [retime(row, d, 1) for row in right]
        reference = [retime(row, d, 0) for row in left]
        sample = bounds(reference, trial, eps, depth, y_window=window)
        if any(sample["matched_J"][0] > cell["upper_J"]
               for cell, a, b in zip(cells, cuts, cuts[1:]) if a <= d <= b):
            raise ArithmeticError("fixed delay exceeds interval ceiling")
        samples.append(dict(lag_legs=str(d), **sample))
    best = max(samples, key=lambda x: x["matched_J"][0])
    return dict(maximum_J=[best["matched_J"][0], max(c["upper_J"] for c in cells)],
                witness_legs=best["lag_legs"], samples=samples, cells=cells,
                tolerance_m=str(eps), offset_m=str(shift), depth=depth)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--tolerance-fm", type=int, default=1)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--offset-fm", type=Q, default=0)
    parser.add_argument("--lags", nargs=2, type=Q, required=True)
    parser.add_argument("--divisions", type=int, default=1)
    parser.add_argument("--knots", nargs="+", type=Q, default=[],
                        help="additional interior lag boundaries in leg durations")
    parser.add_argument("--rounded-caps", action="store_true")
    parser.add_argument("--rebuild-positions", action="store_true")
    args = parser.parse_args()
    inputs = [loads(getattr(args, k).read_text()) for k in ("reference", "trial", "before", "after")]
    runs, histories, flags = inherited_runs(*inputs, rounded_caps=args.rounded_caps)
    if args.rebuild_positions:
        from .shoe_chart_error import rebuild
        runs, charts = zip(*(rebuild(rows, motion)
                             for rows, motion in zip(runs, inputs[2:], strict=True)))
    marked = set().union(*flags.values())
    result_balance = [balance(report["history"][-1], {i for s, i in marked if s == side})
                      for side, report in enumerate(inputs[:2])]
    result = sweep(*runs, Q(args.tolerance_fm, 10**15), args.depth, args.lags,
                   divisions=args.divisions, shift=args.offset_fm/10**15, knots=args.knots)
    result.update(histories=histories, flags={k: sorted(v) for k, v in flags.items()},
                  rounded_caps=args.rounded_caps, balance=result_balance)
    if args.rebuild_positions:
        result["position_errors"] = charts
    print(json.dumps(result, allow_nan=False))
