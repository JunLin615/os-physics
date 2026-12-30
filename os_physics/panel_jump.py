"""Exact support tests for two or three readings around one power change."""
from fractions import Fraction
from itertools import combinations, product

from .panel_partition import _numbers, _range


def _normals(edges, n):
    # Include coordinate edges even at zero reading error. This tests
    # separation transverse to a degenerate (lower dimensional) sum too.
    if n == 2:
        for x, y in edges:
            yield y, -x
    else:
        for (a, b, c), (x, y, z) in combinations(edges, 2):
            yield b*z-c*y, c*x-a*z, a*y-b*x


def _threshold(left, right, relative, error, radii=None):
    (x, a, b), l = left
    (y, c, d), r = right
    n = len(x)
    edges = [x, a, b, y, c, d, (1,)*n]
    edges.extend(tuple(int(i == j) for i in range(n)) for j in range(n))
    limit = Fraction(0)
    for v in _normals(edges, n):
        if not any(v):
            continue
        def dot(w):
            return sum(i*j for i, j in zip(v, w))

        p, q = dot(x), dot(y)
        lo, hi = sorted([(l[0]-r[1])*sum(v), (l[1]-r[0])*sum(v)])
        gap = (max(p-q+lo, q-p-hi)-relative*(abs(p)+abs(q))
               -2*error*sum(map(abs, v)))
        if gap <= 0:
            continue
        # Each gain pair is a common segment of radius relative-jump/2
        # plus independent segments of radius jump/2.
        slope = (sum(abs(dot(w)) for w in (a, b, c, d))-abs(p)-abs(q))/2
        if radii is not None:
            # A gain change no larger than d multiplies the delayed
            # response error. Relax it to an independent box of width
            # ±d times the sum of the two model radii.
            slope += sum(abs(z)*radius for z, radius in zip(v, radii))
        if gap > 2*relative*slope:
            return None
        limit = max(limit, gap/slope)
    return limit


def _midpoint(first, second):
    (x, _, left), bias = first
    right = second[0][-1]
    mid = tuple((a+b)/2 for a, b in zip(left, right))
    radius = tuple(abs(a-b)/2 for a, b in zip(left, right))
    return ((x, tuple(v-w for v, w in zip(x, mid)), mid), bias), radius


def solve(*, source, times_s, jump_s, relative, allowance_K, models, shared_time,
          monotone_bins=False):
    """Find the earliest overlap in gain-jump magnitude for finite timing scenarios.

    For each model supply bias_K=[low,high], step_K at the readings for
    nominal power and delayed_K with one causal step vector per jump time.
    Gains before and after lie in 1 ± relative. Each hypothesis has its
    own gains and constant bias. Reading errors vary independently.
    With monotone_bins, assume each true delayed entry remains between
    its supplied endpoints. Bound the cap over adjacent time intervals.
    """
    if not isinstance(source, str) or not source.strip() or type(shared_time) is not bool:
        raise ValueError("describe source and specify shared_time as a boolean")
    relative, error = _numbers([relative, allowance_K], 2)
    if not 0 <= relative <= 1 or error < 0:
        raise ValueError("invalid power or reading tolerance")
    if not isinstance(times_s, (list, tuple)) or len(times_s) not in (2, 3):
        raise ValueError("give two or three reading times")
    if not isinstance(jump_s, (list, tuple)) or not jump_s:
        raise ValueError("give possible jump times")
    n = len(times_s)
    times = _numbers(times_s, n)
    jumps = _numbers(jump_s, len(jump_s))
    if times[0] <= 0 or tuple(sorted(set(times))) != times or min(jumps) < 0:
        raise ValueError("use increasing positive readings and nonnegative jump times")
    if type(monotone_bins) is not bool or (monotone_bins and (
            len(jumps) < 2 or tuple(sorted(set(jumps))) != jumps)):
        raise ValueError("monotone_bins needs increasing distinct jump times")
    if not isinstance(models, dict) or len(models) < 2:
        raise ValueError("supply at least two competing models")
    tables = {}
    for name, model in models.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(model, dict)
                or model.keys() != {"bias_K", "step_K", "delayed_K"}):
            raise ValueError("expected named bias and step tables")
        bias = _numbers(model["bias_K"], 2)
        steps = _numbers(model["step_K"], n)
        rows = model["delayed_K"]
        if bias[0] > bias[1] or not isinstance(rows, (list, tuple)) or len(rows) != len(jumps):
            raise ValueError("check bias interval and jump count")
        tables[name] = []
        # A single time-invariant response must agree at repeated delays.
        known = dict(zip(times, steps))
        for j, row in zip(jumps, rows):
            late = _numbers(row, n)
            for t, v in zip(times, late):
                if (t <= j and v) or (t > j and known.setdefault(t-j, v) != v):
                    raise ValueError("inconsistent causal step response")
            early = tuple(v-w for v, w in zip(steps, late))
            tables[name].append(((steps, early, late), bias))

        if monotone_bins:
            values = [0]+[known[t] for t in sorted(known)]
            if any(a > b for a, b in zip(values, values[1:])):
                raise ValueError("expected nondecreasing step rises for monotone_bins")

    indices = range(len(jumps))
    checks = []
    best = None
    for x, y in combinations(tables, 2):
        scenarios = zip(indices, indices) if shared_time else product(indices, repeat=2)
        for i, j in scenarios:
            cap = _threshold(tables[x][i], tables[y][j], relative, error)
            if cap is not None and (best is None or cap < best):
                best = cap
            checks.append(dict(models=[x, y], jump_s=[jump_s[i], jump_s[j]],
                               first_overlap=None if cap is None else _range([cap])))
    result = dict(source=source, shared_time=shared_time, times_s=times_s,
                  first_overlap=None if best is None else _range([best]), checks=checks)
    if monotone_bins:
        result["bins"] = []
        lower = None
        bins = range(len(jumps)-1)
        for x, y in combinations(tables, 2):
            scenarios = zip(bins, bins) if shared_time else product(bins, repeat=2)
            for i, j in scenarios:
                left, a = _midpoint(*tables[x][i:i+2])
                right, b = _midpoint(*tables[y][j:j+2])
                cap = _threshold(left, right, relative, error, tuple(u+v for u, v in zip(a, b)))
                if cap is not None and (lower is None or cap < lower):
                    lower = cap
                result["bins"].append(dict(models=[x, y], jump_s=[jump_s[i:i+2], jump_s[j:j+2]],
                                           relaxed_cap=None if cap is None else _range([cap])))
        result["timing"] = dict(separate=lower is None,
                                lower=None if lower is None else _range([lower])[0],
                                upper=None if best is None else _range([best])[1])
    return result
