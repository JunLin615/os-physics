"""Aperiodic held thermometer bank with bounded inter-refresh times."""

from bisect import bisect_left

from .refresh_clock import _number, _starts


def _merge(rows):
    """Union of left-open right-closed time intervals."""
    merged = []
    for a, b in sorted(rows):
        if a >= b:
            continue
        if merged and a <= merged[-1][1]:
            merged[-1] = merged[-1][0], max(b, merged[-1][1])
        else:
            merged.append((a, b))
    return merged


def _reach(times, starts, low, high, work_limit):
    # Latest refresh lies strictly after t-high, including on a tied read.
    reachable = [(times[0] - high, times[0])]
    history = []
    cost = 0
    for j in range(1, len(times)):
        before, now = times[j - 1 : j + 1]
        left = now - high
        if starts[j]:
            left = max(left, times[starts[j] - 1])
        previous = reachable
        choices = list(previous)
        while previous:
            cost += len(previous)
            if cost > work_limit:
                raise ArithmeticError("refresh propagation exceeded work_limit")
            previous = _merge(
                (max(a + low, before), min(b + high, now)) for a, b in previous
            )
            choices.extend(previous)
        history.append(_merge(choices))
        reachable = _merge((max(a, left), b) for a, b in history[-1])
        if not reachable:
            return dict(feasible=False, first_impossible_row=j)
    # Recover one chain backwards through each intervening update.
    x = reachable[-1][1]
    ticks = [x]
    for j in range(len(times) - 1, 0, -1):
        boundary = times[j - 1]
        while x > boundary:
            # Within this gap, intermediate ticks need not satisfy
            # the final observation until we reach x itself.
            intervals = history[j - 1]
            i = bisect_left(intervals, (x - low,)) - 1
            if i < 0 or intervals[i][1] < x - high:
                raise ArithmeticError("failed to reconstruct refresh path")
            x = min(intervals[i][1], x - low)
            ticks.append(x)
    ticks.reverse()
    return dict(
        feasible=True,
        refresh_s=list(map(str, ticks)),
        final_latest_open_closed_s=[[str(a), str(b)] for a, b in reachable],
    )


def solve(
    *,
    source,
    times_s,
    channels_K,
    min_period_s,
    max_period_s,
    error_K=0,
    work_limit=2000000,
):
    """All channels read together. Every completed update can change all values."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the clock and temperature data")
    if not isinstance(times_s, list) or len(times_s) < 2:
        raise ValueError("need at least two times")
    times = list(map(_number, times_s))
    low, high, error = map(_number, (min_period_s, max_period_s, error_K))
    if (
        low <= 0
        or high < low
        or error < 0
        or type(work_limit) is not int
        or work_limit < 1
        or any(b <= a for a, b in zip(times, times[1:]))
    ):
        raise ValueError("check period range, error, work limit and time order")
    if not isinstance(channels_K, dict) or not channels_K:
        raise ValueError("supply named channels")
    columns = []
    for key, v in channels_K.items():
        if (
            not isinstance(key, str)
            or not key.strip()
            or not isinstance(v, list)
            or len(v) != len(times)
        ):
            raise ValueError("need named channels matching times")
        columns.append(list(map(_number, v)))
        if min(columns[-1]) <= 0:
            raise ValueError("positive absolute temperatures required")
    result = _reach(times, list(_starts(columns, 2 * error)), low, high, work_limit)
    return dict(result, source=source)
