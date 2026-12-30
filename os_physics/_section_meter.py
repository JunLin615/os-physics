"""One positive common gain and zero for sequential section readings."""
from fractions import Fraction as Q
from itertools import combinations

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
    if (not isinstance(spec, dict) or set(spec) != keys
            or not isinstance(spec["source"], str) or not spec["source"].strip()
            or spec["axis"] not in ("x", "y", "z")):
        raise ValueError("section_meter needs source, axis, gain, zero_N, model_error_N and observations")
    observations, errors = spec["observations"], spec["model_error_N"]
    if (not isinstance(errors, dict) or errors.keys() != sections.keys()
            or not isinstance(observations, dict) or not observations
            or not observations.keys() <= sections.keys()):
        raise ValueError("supply model errors for all sections and observations on named sections")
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
            individual[name] = bool(zlo+min(lo*a, hi*a) <= value+e
                                    and zhi+max(lo*b, hi*b) >= value-e)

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
