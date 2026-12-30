"""Separate stress and cap rounding at a stored Coulomb stroke start."""
import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads


def _scale(x, y, a, dx, dy, da):
    # All widths and magnitudes are nonnegative binary rationals. Align
    # their units before squaring so that a tangency is decided exactly.
    values = (x, y, a, dx, dy, da)
    unit = max(t.denominator for t in values)
    x, y, a, dx, dy, da = (int(t*unit) for t in values)
    grid = 1 << 48

    def disjoint(n):
        return (max(0, grid*x-n*dx)**2 + max(0, grid*y-n*dy)**2
                > (grid*a+n*da)**2)

    excluded = disjoint(grid)
    lo, hi = 0, grid
    while disjoint(hi):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if disjoint(mid):
            lo = mid
        else:
            hi = mid
    return dict(excluded=excluded,
                minimum_scale=[_round(Q(lo, grid), -1), _round(Q(hi, grid))])


def margin(chord):
    """Return None for an admissible stored vector. Never change the stroke."""
    x, y = chord["initial_Pa"]
    a = chord["cap_Pa"][0]
    k = chord["stiffness_Pa_m"]
    if any(type(t) not in (float, int) or not math.isfinite(t) or float(t) != t
           for t in (x, y, a, k)) or a < 0 or k <= 0:
        raise ValueError("finite stress, nonnegative cap and positive stiffness required")
    x, y = abs(x), abs(y)
    excess = Q(x)**2+Q(y)**2-Q(a)**2
    if excess <= 0:
        return None
    upper = math.nextafter(a, math.inf)
    if not math.isfinite(upper):
        raise ValueError("finite upper neighbor of initial cap required")
    dx, dy = ((Q(t)-Q(math.nextafter(t, 0.)))/2 for t in (x, y))
    da = (Q(upper)-Q(a))/2
    args = Q(x), Q(y), Q(a)
    energy = excess/(2*Q(k))
    return dict(excess_storage_J_m2=[_round(energy, -1), _round(energy)],
                stress_only=_scale(*args, dx, dy, Q()),
                cap_only=_scale(*args, Q(), Q(), da),
                joint=_scale(*args, dx, dy, da))


def summarize(records):
    rows = []
    for row in records:
        result = margin(row["chord"])
        if result is not None:
            rows.append(dict(piece=row["piece"], **result))
    cases = {}
    for name in ("stress_only", "cap_only", "joint"):
        cases[name] = dict(excluded=sum(r[name]["excluded"] for r in rows),
                           maximum_scale=[max((r[name]["minimum_scale"][i] for r in rows),
                                              default=0.) for i in (0, 1)])
    return dict(pieces=len(records), outside=len(rows), **cases,
                maximum_excess_J_m2=[max((r["excess_storage_J_m2"][i] for r in rows),
                                         default=0.) for i in (0, 1)], records=rows)


def study(report):
    return {name: summarize(state["capacity_audit"]["records"])
            for name, state in (("seed", report["baseline"]), ("final", report["history"][-1]))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    print(json.dumps(study(loads(parser.parse_args().report.read_text())), allow_nan=False))
