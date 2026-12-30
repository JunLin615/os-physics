"""Joint calibration and thermal constraints on a clock driving a sample-and-hold."""

from .clock_checks import _clip
from ._refresh_history import _bands, _signals
from .refresh_clock import _number


def _intersect(a, b):
    out = []
    i = j = 0
    while i < len(a) and j < len(b):
        start, end = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if start <= end:
            out.append((start, end))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return out


def _union(rows):
    out = []
    for a, b in sorted(rows):
        if out and out[-1][1] >= a:
            out[-1] = out[-1][0], max(out[-1][1], b)
        else:
            out.append((a, b))
    return out


def _constraints(spec, marks, end, slow, fast):
    if (not isinstance(spec, dict) or set(spec) != {
            "period_s", "phase_s", "readings", "history", "error_K"}
            or not isinstance(spec["readings"], dict) or not spec["readings"]):
        raise ValueError("held needs period_s, phase_s, readings, history and error_K")
    period, phase, error = map(_number, (spec["period_s"], spec["phase_s"], spec["error_K"]))
    if period <= 0 or error < 0:
        raise ValueError("check refresh period and read error")
    observations = []
    for key, pairs in spec["readings"].items():
        if not isinstance(key, str) or not key.strip() or not isinstance(pairs, list) or not pairs:
            raise ValueError("give nonempty readings per named channel")
        for pair in pairs:
            if not isinstance(pair, list) or len(pair) != 2:
                raise ValueError("each reading needs nominal seconds and kelvin")
            t, y = map(_number, pair)
            tick = phase + ((t-phase)//period)*period
            if tick < 0 or t > end or y <= 0:
                raise ValueError("read and preceding update must be in run, temperature positive")
            observations.append((tick, key, y))
    times, signals = _signals(spec["history"], spec["readings"],
                              slow*min(observations)[0], fast*max(observations)[0])
    allowed = {t: [(a, b)] for t, a, b in marks}
    for tick, key, y in observations:
        rows = _bands(times, signals[key], y, error, slow*tick, fast*tick)
        allowed[tick] = _intersect(allowed[tick], rows) if tick in allowed else rows
    return dict(sorted(allowed.items()))


def _scales(allowed, low, high, rate, budget):
    # Relax disconnected bands to their hulls. Branch only when necessary.
    stack = [(allowed, low, high)]
    result = []
    while stack:
        budget[0] -= 1
        if budget[0] < 0:
            raise ArithmeticError("clock branch_limit exceeded")
        rows, a, b = stack.pop()
        if not all(rows.values()) or a > b:
            continue
        if a == b:
            if _witness(rows, a, rate):
                result.append((a, b))
            continue
        marks = [(t, bands[0][0], bands[-1][1]) for t, bands in rows.items()]
        a, b = _clip(a, b, rate, marks)
        if a > b:
            continue
        split = next((t for t, bands in rows.items() if len(bands) > 1), None)
        if split is None:
            result.append((a, b))
        else:
            bands = rows[split]
            mid = len(bands)//2
            for half in (bands[:mid], bands[mid:]):
                stack.append((rows | {split: half}, a, b))
    return _union(result)


def _witness(allowed, scale, rate):
    reached = {}
    prev = None
    for t, bands in allowed.items():
        if prev is not None:
            dt = t-prev
            steps = _union((a+(scale-rate)*dt, b+(scale+rate)*dt) for a, b in reached[prev])
            bands = _intersect(bands, steps)
        if not bands:
            return None
        reached[t] = bands
        prev = t
    true = reached[prev][0][0]
    clock = []
    for t, bands in reversed(reached.items()):
        dt = prev-t
        true = _intersect(bands, [(true-(scale+rate)*dt, true-(scale-rate)*dt)])[0][0]
        clock.append([str(t), str(true)])
        prev = t
    return clock[::-1]


def match(source, held, branch_limit, low, high, rate, data):
    if (not isinstance(held, dict) or held.keys() != data.keys()
            or type(branch_limit) is not int or branch_limit < 1):
        raise ValueError("match held data to every run and use a positive integer branch_limit")
    if low > high:
        return dict(source=source, feasible=False, scale_intervals=[])
    constraints = {
        name: _constraints(held[name], marks, end, low-rate, high+rate)
        for name, (marks, end) in data.items()
    }
    scales = [(low, high)]
    budget = [branch_limit]
    for rows in constraints.values():
        scales = _intersect(scales, _scales(rows, low, high, rate, budget))
        if not scales:
            break
    result = dict(source=source, feasible=bool(scales),
                  scale_intervals=[[str(a), str(b)] for a, b in scales])
    if scales:
        scale = scales[0][0]
        result.update(scale_witness=str(scale), clocks_s={
            name: _witness(rows, scale, rate) for name, rows in constraints.items()})
    return result
