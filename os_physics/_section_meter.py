"""One positive common gain and zero for sequential section readings."""
from fractions import Fraction as Q
from itertools import combinations
from math import lcm

from .monitor_bracket import _number, _round


def _bounds(values):
    if not isinstance(values, list) or len(values) != 2:
        raise ValueError("meter ranges need two endpoints")
    a, b = (_number(v, True) for v in values)
    if a > b:
        raise ValueError("reversed meter range")
    return a, b


def _out(lo, hi):
    return [_round(lo, -1), _round(hi)]


def _line(row, gain):
    return row[0]+gain*row[1]


def _margin(lower, upper, lo, hi):
    """Minimize the required extra half-width over reciprocal gain."""
    # Each lower-vs-upper comparison costs an extra g*delta on every
    # observation involved. The prior zero bounds are never enlarged.
    lines = {Q(): Q()}
    for c, m, left in lower:
        for d, n, right in upper:
            k = int(left is not None)+int(right is not None)
            if k:
                slope, offset = (c-d)/k, Q(m-n)/k
                lines[slope] = max(offset, lines.get(slope, offset))

    # Upper envelope of affine functions in h=1/g, sorted by slope.
    hull = []
    for slope, offset in sorted(lines.items()):
        while hull:
            start, a, b = hull[-1]
            cross = (b-offset)/(slope-a)
            if start is None or cross > start:
                break
            hull.pop()
        hull.append((cross if hull else None, slope, offset))
    # Convex envelope decreases until its first nonnegative slope.
    start = next(start for start, slope, _ in hull if slope >= 0)
    h = 1/hi if start is None else min(1/lo, max(start, 1/hi))
    gain = 1/h
    extra = max(a*h+b for a, b in lines.items())
    zero = max(_line(r, gain)-(gain*extra if r[2] is not None else 0) for r in lower)
    if any(zero > _line(r, gain)+(gain*extra if r[2] is not None else 0) for r in upper):
        raise ArithmeticError("invalid minimum-error calibration")
    return dict(extra_N=_out(extra, extra), exact_N=str(extra),
                gain=str(gain), zero_N=str(zero))


def compare(sections, spec):
    keys = {"source", "axis", "gain", "zero_N", "model_error_N", "observations"}
    if (not isinstance(spec, dict) or set(spec) - {"shared_mode_N", "shared_modes_N"} != keys
            or not isinstance(spec["source"], str) or not spec["source"].strip()
            or spec["axis"] not in ("x", "y", "z")):
        raise ValueError("section_meter needs source, axis, gain, zero_N, model_error_N and observations")
    observations, errors = spec["observations"], spec["model_error_N"]
    if (not isinstance(errors, dict) or errors.keys() != sections.keys()
            or not isinstance(observations, dict) or not observations
            or not observations.keys() <= sections.keys()):
        raise ValueError("supply model errors for all sections and observations on named sections")
    if "shared_mode_N" in spec and "shared_modes_N" in spec:
        raise ValueError("choose one shared mode format")
    modes = {}
    if "shared_mode_N" in spec or "shared_modes_N" in spec:
        raw = spec.get("shared_modes_N", {"single": spec.get("shared_mode_N")})
        if not isinstance(raw, dict) or not raw:
            raise ValueError("shared_modes_N requires named modes")
        for label, values in raw.items():
            if (not isinstance(label, str) or not label.strip() or not isinstance(values, dict)
                    or values.keys() != sections.keys()):
                raise ValueError("each mode requires a signed coefficient per section")
            modes[label] = {key: _number(v, True) for key, v in values.items()}
    lo, hi = _bounds(spec["gain"])
    if lo <= 0:
        raise ValueError("meter gain must stay positive")
    zlo, zhi = _bounds(spec["zero_N"])
    axis = "xyz".index(spec["axis"])
    lower, upper = [(zlo, 0, None)], [(zhi, 0, None)]
    forces, individual = {}, {}
    for name, row in sections.items():
        force = _number(row["positive_normal_force_N"][axis], True)
        error = _number(errors[name])
        a, b = force-error, force+error
        forces[name] = a, b
        if name in observations:
            record = observations[name]
            if not isinstance(record, dict) or set(record) != {"value_N", "error_N"}:
                raise ValueError("each observation needs value_N and error_N")
            value, e = _number(record["value_N"], True), _number(record["error_N"])
            lower.append((value-e, -b, name))
            upper.append((value+e, -a, name))
            for mode in modes.values():
                a -= abs(mode[name])
                b += abs(mode[name])
            individual[name] = bool(zlo+min(lo*a, hi*a) <= value+e
                                    and zhi+max(lo*b, hi*b) >= value-e)

    if modes:
        return _shared(spec, modes, forces, individual, lower, upper, lo, hi)
    result = dict(source=spec["source"], axis=spec["axis"], individual=individual,
                  compatible=False, minimum_extra=_margin(lower, upper, lo, hi))
    # All lower zero bounds must be <= all upper bounds at one gain.
    # Keep the pair responsible for each tight scalar bound.
    causes = [None, None]
    for c, m, left in lower:
        for d, n, right in upper:
            if m == n:
                if c > d:
                    return dict(result, conflict=dict(parallel=[left, right], gap_N=str(c-d)))
                continue
            limit = (d-c)/(m-n)
            if m < n and limit > lo:
                lo, causes[0] = limit, [left, right]
            if m > n and limit < hi:
                hi, causes[1] = limit, [left, right]
    if lo > hi:
        return dict(result, conflict=dict(lower_gain=str(lo), upper_gain=str(hi),
                                          lower_pair=causes[0], upper_pair=causes[1]))

    # All projected endpoints are attained at a gain endpoint or a kink
    # in one of the two offset envelopes. Include singleton feasible sets.
    gains = {lo, hi}
    for rows in (lower, upper):
        for (a, m, _), (b, n, _) in combinations(rows, 2):
            if m != n and lo < (b-a)/(m-n) < hi:
                gains.add((b-a)/(m-n))
    vertices = [(g, z) for g in sorted(gains)
                for z in (max(_line(r, g) for r in lower), min(_line(r, g) for r in upper))]
    predictions = {}
    for name, (a, b) in forces.items():
        if name not in observations:
            predictions[name] = _out(min(z+g*a for g, z in vertices),
                                     max(z+g*b for g, z in vertices))
    return dict(result, compatible=True, gain=_out(lo, hi),
                zero_N=_out(min(z for _, z in vertices), max(z for _, z in vertices)),
                witness=dict(gain=str(lo), zero_N=str(vertices[0][1])),
                held_out_N=predictions)


def _integer_row(row):
    scale = lcm(*(x.denominator for x in row))
    return tuple(int(x*scale) for x in row)


def _intersection(rows):
    """Solve active planes with integer elimination and rational back substitution."""
    rows = list(rows)
    n = len(rows)
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[i], rows[pivot] = rows[pivot], rows[i]
        a = rows[i]
        for j in range(i+1, n):
            b = rows[j]
            if b[i]:
                rows[j] = tuple(a[i]*v-b[i]*u for u, v in zip(a, b))
    point = [Q()]*n
    for i in reversed(range(n)):
        row = rows[i]
        point[i] = (Q(row[-1])-sum(a*x for a, x in zip(row, point)))/row[i]
    return point


def _shared(spec, modes, forces, individual, lower, upper, lo, hi):
    # Coordinates are reciprocal gain h, common amplitude s, scaled zero
    # t=h*zero and extra independent force half-width e. All planes are
    # affine. The e=0 face includes the entire feasible calibration set.
    labels = tuple(modes)
    n = len(labels)
    zeros = (0,)*n
    planes = [(0, *zeros, 0, -1, 0), (1, *zeros, 0, 0, 1/lo), (-1, *zeros, 0, 0, -1/hi)]
    for i in range(n):
        for sign in (1, -1):
            planes.append((0, *zeros[:i], sign, *zeros[i+1:], 0, 0, 1))
    for sign, rows in ((1, lower), (-1, upper)):
        for c, m, name in rows:
            signed = [-sign*mode.get(name, 0) for mode in modes.values()]
            planes.append((sign*c, *signed, -sign, -int(name is not None), -sign*m))
    planes = list(dict.fromkeys(map(_integer_row, planes)))
    best = None
    feasible = set()
    for active in combinations(planes, n+3):
        # Combinations containing the zero-extra plane come first.
        if feasible and active[0] != planes[0]:
            break
        point = _intersection(active)
        if point is None:
            continue
        h, *s, t, e = point
        if e < 0 or (best and e > best[0]):
            continue
        if any(sum(a*x for a, x in zip(row, point)) > row[-1] for row in planes):
            continue
        candidate = (e, 1/h, t/h, tuple(s))
        if best is None or candidate < best:
            best = candidate
        if not e:
            feasible.add(candidate[1:])
    if best is None:
        raise ArithmeticError("no vertex for relaxed shared calibration")
    e, gain, zero, amplitude = best
    single = "shared_mode_N" in spec
    key = "shared_mode_N" if single else "shared_modes_N"

    def format_modes(values):
        return values[0] if single else dict(zip(labels, values))

    witness = dict(gain=str(gain), zero_N=str(zero), amplitude=format_modes(list(map(str, amplitude))))
    result = dict(source=spec["source"], axis=spec["axis"], individual=individual,
                  compatible=bool(feasible), **{key: spec[key].copy()},
                  minimum_extra=dict(extra_N=_out(e, e), exact_N=str(e), **witness))
    if not feasible:
        return dict(result, conflict=dict(required_extra_N=str(e)))

    def bounds(values):
        values = list(values)
        return _out(min(values), max(values))

    def shift(s, key):
        return sum(a*m[key] for a, m in zip(s, modes.values()))

    predictions = {key: bounds(z+g*(f+shift(s, key)) for g, z, s in feasible for f in pair)
                   for key, pair in forces.items() if key not in spec["observations"]}
    gains, zeros, amplitudes = zip(*feasible)
    return dict(result, gain=bounds(gains), zero_N=bounds(zeros),
                amplitude=format_modes([bounds(v) for v in zip(*amplitudes)]),
                witness=witness, held_out_N=predictions)
