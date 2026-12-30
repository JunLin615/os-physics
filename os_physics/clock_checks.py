"""Shared mean scale and independently varying residual rates between clock checks."""

from fractions import Fraction as F

from .refresh_clock import _number


def _maxima(marks, end, scale, rate, sign):
    # For this scale the signed upper envelope is the lower hull of
    # cones with slopes ±rate. Include the exact origin in every run.
    def cap(mark):
        t, lo, hi = mark
        return sign * ((hi if sign > 0 else lo) - scale * t)

    times = [m[0] for m in marks]
    values = list(map(cap, marks))
    for i in range(1, len(times)):
        values[i] = min(values[i], values[i - 1] + rate * (times[i] - times[i - 1]))
    for i in range(len(times) - 2, -1, -1):
        values[i] = min(values[i], values[i + 1] + rate * (times[i + 1] - times[i]))
    best = values[-1] + rate * (end - times[-1]), end
    if rate:
        for a, b, u, v in zip(times, times[1:], values, values[1:]):
            mid = (a + b + (v - u) / rate) / 2
            best = max(best, (u + rate * (mid - a), mid))
    return best


def _slope(marks, sign):
    """Largest required average speed after optionally negating physical times."""
    hull = []
    best = None
    for t, lo, hi in marks:
        if sign < 0:
            lo, hi = -hi, -lo
        if hull:
            # Slopes to the new lower endpoint peak at a tangent to
            # the lower hull of the previous upper endpoints.
            left, right = 0, len(hull) - 1
            while left < right:
                i = (left + right) // 2
                x, y = hull[i]
                u, v = hull[i+1]
                if (lo-y)*(u-x) > (v-y)*(t-x):
                    left = i+1
                else:
                    right = i
            x, y = hull[left]
            slope = (lo-y)/(t-x)
            if best is None or slope > best:
                best = slope
        while len(hull) >= 2:
            (x, y), (u, v) = hull[-2:]
            if (hi-y)*(u-x) > (v-y)*(t-x):
                break
            hull.pop()
        hull.append((t, hi))
    return best


def _clip(low, high, rate, marks):
    if len(marks) > 1:
        low = max(low, _slope(marks, 1) - rate)
        high = min(high, -_slope(marks, -1) + rate)
    return low, high


def _parse(scale, rate, runs):
    if (
        not isinstance(scale, list)
        or len(scale) != 2
        or not isinstance(runs, dict)
        or not runs
    ):
        raise ValueError("give a scale range and named runs")
    low, high = map(_number, scale)
    rate = _number(rate)
    if not 0 <= rate < low <= high:
        raise ValueError("the rate allowance must preserve a positive clock speed")
    data = {}
    for name, run in runs.items():
        if (
            not isinstance(name, str)
            or not name.strip()
            or not isinstance(run, dict)
            or run.keys() != {"end_s", "checks_s"}
            or not isinstance(run["checks_s"], list)
        ):
            raise ValueError("each named run needs end_s and checks_s")
        end = _number(run["end_s"])
        if end <= 0:
            raise ValueError("positive duration required")
        marks = [(F(0), F(0), F(0))]
        for check in run["checks_s"]:
            if not isinstance(check, list) or len(check) != 3:
                raise ValueError("give nominal time and two physical bounds per check")
            t, a, b = map(_number, check)
            if not marks[-1][0] < t <= end or a > b:
                raise ValueError("ordered clock checks after zero required")
            marks.append((t, a, b))
        low, high = _clip(low, high, rate, marks)
        data[name] = marks, end
    return low, high, rate, data


def _audit(scale, rate, runs):
    low, high, rate, data = _parse(scale, rate, runs)
    if low > high:
        return None
    limits = {}
    for name, (marks, end) in data.items():
        pos = _maxima(marks, end, low, rate, 1)
        neg = _maxima(marks, end, high, rate, -1)
        limits[name] = (pos, neg)
    return low, high, limits


def solve(*, source, scale, rate, runs, held=None, branch_limit=10000):
    """Each run starts at true time zero and has its own bounded residual rate."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the independent timing evidence")
    if held is not None:
        from ._held_clock import match
        return match(source, held, branch_limit, *_parse(scale, rate, runs))
    audit = _audit(scale, rate, runs)
    if audit is None:
        return dict(source=source, feasible=False)
    low, high, limits = audit

    def witness(point, sign):
        size, t = point
        return dict(
            nominal_s=str(t),
            residual_s=str(sign * size),
            scale=str(low if sign > 0 else high),
        )

    return dict(
        source=source,
        feasible=True,
        scale=[str(low), str(high)],
        radius_s=str(max(max(a[0], b[0]) for a, b in limits.values())),
        extrema={
            name: dict(upper=witness(a, 1), lower=witness(b, -1))
            for name, (a, b) in limits.items()
        },
    )
