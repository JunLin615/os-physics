"""Check spatial-effect signs at one exposure shared by three time resolutions."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json

from os_physics.panel_partition import _range
from .fixture_gate import _primitive
from .fixture_gate_width import _ratios, _split, _triangles


def _conflict(a, b):
    """A convex blend of two cubic residuals is nonpositive on the cell."""
    low, high = F(0), F(1)
    for x, y in zip(a, b, strict=True):
        # Require lambda*x + (1-lambda)*y <= 0 at each Bernstein control.
        if x > y:
            high = min(high, F(-y)/(x-y))
        elif x < y:
            low = max(low, F(-y)/(x-y))
        elif y > 0:
            return False
        if low > high:
            return False
    return True


def _durations(tri):
    """Degree-elevated linear durations in _ratios control order."""
    widths = [y-x for x, y in tri]
    edges = [((3-k)*widths[i]+k*widths[(i+1)%3])/3 for i in range(3) for k in (1, 2)]
    return widths+edges+[sum(widths)/3]


def patterns(pairs, first_s, last_s, short_s, long_s, *, budget=128):
    if len(pairs) != 3:
        raise ValueError("need three spatial pairs")
    return _patterns(pairs, first_s, last_s, short_s, long_s, budget, 0)


def _patterns(pairs, first_s, last_s, short_s, long_s, budget, margin_nrad, offsets=((0, 0),), target=None):
    first, last, short, long, margin = map(F, (first_s, last_s, short_s, long_s, margin_nrad))
    if not (first < last and 0 < short < long and type(budget) is int and budget >= 0 and margin >= 0):
        raise ValueError("need increasing ranges and nonnegative margin and budget")
    cuts = set()

    def integrate(rows):
        knots, area = _primitive(rows)
        if any(first+dx < knots[0] or last+long+dy > knots[-1] for dx, dy in offsets):
            raise ValueError("incomplete gate coverage")
        cuts.update(knots)
        return area

    def difference(coarse, fine):
        a, b = integrate(coarse), integrate(fine)
        return lru_cache(None)(lambda t: b(t)-a(t))

    terms = [difference(*pair) for pair in pairs]
    # Every translated primitive must stay in one polynomial piece per cell.
    starts = sorted({first, last} | {t-x for x, _ in offsets for t in cuts if first < t-x < last})
    ends = sorted({first+short, last+long} | {t-y for _, y in offsets for t in cuts
                                            if first+short < t-y < last+long})

    @lru_cache(None)
    def controls(tri):
        return [_ratios([(a+x, b+y) for a, b in tri], p)
                for x, y in offsets for p in terms]

    initial = list(_triangles(starts, ends, short, long))
    results = []
    choices = product((-1, 1), repeat=len(pairs)) if target is None else [tuple(target)]
    for signs in choices:
        # Maximize the smallest signed mean. Any sample over the margin
        # witnesses this pattern. An upper bound at or below the margin rules it out.
        repeated = signs*len(offsets)

        def score(values):
            return min(s*v for s, v in zip(repeated, values, strict=True))

        def upper(tri):
            rows = controls(tri)
            bound = min(max(s*v for v in row) for s, row in zip(repeated, rows, strict=True))
            if len(offsets) > 1 and bound > margin:
                # The ratios at different width offsets do not share
                # Bernstein weights. Restore the shifted denominators
                # before combining any two threshold inequalities.
                widths = _durations(tri)
                residuals = []
                for i, (sign, values) in enumerate(zip(repeated, rows, strict=True)):
                    if min(sign*v for v in values) > margin:
                        continue
                    x, y = offsets[i//len(pairs)]
                    residuals.append([(sign*v-margin)*(w+y-x)
                                      for v, w in zip(values, widths, strict=True)])
                if any(_conflict(a, b) for a, b in combinations(residuals, 2)):
                    return margin
            return bound

        cells = {tri: upper(tri) for tri in initial}
        checked = initial
        best = None
        for n in range(budget+1):
            for tri in checked:
                for pt, values in zip(tri, zip(*controls(tri))):
                    hit = score(values)
                    if best is None or hit > best:
                        best, gate, witness = hit, pt, values
            parent = max(cells, key=cells.get)
            bound = cells[parent]
            if best > margin or bound <= margin or n == budget:
                break
            del cells[parent]
            checked = _split(parent)
            cells.update((tri, upper(tri)) for tri in checked)
        row = dict(signs=signs, splits=n, best_margin_nrad=_range([best, bound]))
        if best > margin:
            row.update(status="witnessed", endpoints_s=list(map(str, gate)),
                       changes_nrad=[_range([v]) for v in witness[:len(signs)]])
        elif bound <= margin:
            row.update(status="excluded")
        else:
            row.update(status="unresolved")
        results.append(row)
    return dict(trigger_s=[first_s, last_s], width_s=[short_s, long_s], budget=budget, patterns=results)


def check_overlap(a, b):
    fields = ("axis", "mass", "counts", "depth", "transfer_J", "stations_m", "alpha_per_s", "beta_s")
    if b["substeps"] != 2*a["substeps"] or any(a.get(k) != b.get(k) for k in fields):
        raise ValueError("need adjacent time refinements with the same physical settings")
    for x, y in (("time", "base"), ("both", "space")):
        if any(a[k][x] != b[k][y] for k in ("angle_traces", "rows")):
            raise ValueError("inconsistent overlap at the shared time resolution")


def study(a, b, *args, **kwargs):
    if any("unresolved" in r for r in (a, b)):
        return dict(unresolved=[r.get("unresolved") for r in (a, b)])
    check_overlap(a, b)
    pairs = [(r["angle_traces"][x], r["angle_traces"][y]) for r, x, y in
             ((a, "base", "space"), (a, "time", "both"), (b, "time", "both"))]
    return dict(patterns(pairs, *args, **kwargs), axis=a["axis"],
                total_steps=[a["substeps"]*k for k in (2, 4, 8)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2)
    for k in ("first_s", "last_s", "short_s", "long_s"):
        p.add_argument(k, type=float)
    p.add_argument("--budget", type=int, default=128)
    settings = vars(p.parse_args())
    runs = []
    for file in settings.pop("files"):
        with open(file, encoding="utf8") as stream:
            runs.append(json.load(stream))
    print(json.dumps(study(*runs, **settings), allow_nan=False))
