"""Bound a fixed-width exposure over a common range of trigger times."""
import argparse
from bisect import bisect_right
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range


CONTRASTS = {
    "interaction": (("both", 1), ("space", -1), ("time", -1), ("base", 1)),
    "space_at_coarse_time": (("space", 1), ("base", -1)),
    "space_at_fine_time": (("both", 1), ("time", -1)),
    "time_at_coarse_space": (("time", 1), ("base", -1)),
    "time_at_fine_space": (("both", 1), ("space", -1)),
}


def _primitive(rows):
    """Exact integral of the supplied linear-velocity segments from the first knot."""
    t, y, v = zip(*((F(r["time_s"]), F(r["tilt_nrad"]), F(r["tilt_rate_nrad_s"]))
                    for r in rows))
    if len(t) < 2 or any(b <= a for a, b in zip(t, t[1:])):
        raise ValueError("need increasing trajectory knots")

    def area(i, h):
        return h*(y[i]+h*(v[i]/2+h*(v[i+1]-v[i])/(6*(t[i+1]-t[i]))))

    total = [F(0)]
    for i in range(len(t)-1):
        total.append(total[-1]+area(i, t[i+1]-t[i]))

    def integral(at):
        i = min(len(t)-2, bisect_right(t, at)-1)
        return total[i]+area(i, at-t[i])

    return t, integral


def _controls(a, b, mean):
    # Cubic Bernstein coefficients from values at 0, 1/3, 2/3, 1.
    u, x, y, v = (mean(a+i*(b-a)/3) for i in range(4))
    return u, (18*x-9*y-5*u+2*v)/6, (18*y-9*x-5*v+2*u)/6, v


def _segments(traces, first, last, width, contrast):
    cuts = {first, last}
    terms = []
    if contrast not in CONTRASTS:
        raise ValueError("unknown pulse contrast")
    for key, sign in CONTRASTS[contrast]:
        knots, primitive = _primitive(traces[key])
        if first < knots[0] or last+width > knots[-1]:
            raise ValueError("trajectory does not cover every trigger and gate end")
        cuts.update(x for t in knots for x in (t, t-width) if first < x < last)
        terms.append((sign, primitive))

    def mean(t):
        return sum(s*(p(t+width)-p(t)) for s, p in terms)/width

    cuts = sorted(cuts)
    return cuts, mean


def slide(traces, first_s, last_s, width_s, *, contrast="interaction", tolerance_nrad=1.e-10, budget=64):
    """Enclose minimum and maximum signed space-time means for stored traces."""
    first, last, width, tol = map(F, (first_s, last_s, width_s, tolerance_nrad))
    if not first < last or width <= 0 or tol < 0 or type(budget) is not int or budget < 0:
        raise ValueError("check trigger range, gate width, tolerance and budget")
    cuts, mean = _segments(traces, first, last, width, contrast)
    cells = {(a, b): _controls(a, b, mean) for a, b in zip(cuts, cuts[1:])}
    for n in range(budget+1):
        low = min(cells, key=lambda pair: min(cells[pair]))
        high = max(cells, key=lambda pair: max(cells[pair]))
        lower, upper = min(cells[low]), max(cells[high])
        hits = {t: y for (a, b), r in cells.items() for t, y in ((a, r[0]), (b, r[-1]))}
        x, y = min(hits, key=hits.get), max(hits, key=hits.get)
        low_gap, high_gap = hits[x]-lower, upper-hits[y]
        if max(low_gap, high_gap) <= tol or n == budget:
            break
        a, b = low if low_gap > high_gap else high
        mid = (a+b)/2
        cells[a, mid], cells[mid, b] = _controls(a, mid, mean), _controls(mid, b, mean)
        del cells[a, b]

    out = dict(first_s=first_s, last_s=last_s, width_s=width_s,
               tolerance_nrad=tolerance_nrad, budget=budget, splits=n,
               minimum_nrad=_range([lower, hits[x]]), maximum_nrad=_range([hits[y], upper]),
               sampled_min_start_s=str(x), sampled_max_start_s=str(y))
    if contrast != "interaction":
        out["contrast"] = contrast
    if max(low_gap, high_gap) > tol:
        out["unresolved"] = "trigger subdivision budget exhausted"
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", help="fixture_pulse_exposure JSON")
    parser.add_argument("first_s", type=float)
    parser.add_argument("last_s", type=float)
    parser.add_argument("width_s", type=float)
    parser.add_argument("--tolerance-nrad", type=float, default=1.e-10)
    parser.add_argument("--contrast", choices=CONTRASTS, default="interaction")
    parser.add_argument("--budget", type=int, default=64)
    args = vars(parser.parse_args())
    with open(args.pop("file"), encoding="utf8") as source:
        run = json.load(source)
    result = (dict(unresolved=run["unresolved"]) if "unresolved" in run
              else slide(run["angle_traces"], **args))
    print(json.dumps(result, allow_nan=False))
