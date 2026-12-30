"""Serial read compatibility with specified continuous, piecewise linear signals."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as F

from .refresh_clock import _number


def _bands(times, values, reading, error, start, end):
    """Closed update intervals giving an acceptable indication."""
    bands = []
    for i in range(min(bisect_right(times, start)-1, len(times)-2), len(times)-1):
        a, b = times[i:i+2]
        if a > end:
            break
        u, v = values[i:i+2]
        lo, hi = max(start, a), min(end, b)
        if u == v:
            if abs(u-reading) > error:
                continue
        else:
            t = a + (reading-u)*(b-a)/(v-u)
            d = error*(b-a)/abs(v-u)
            lo, hi = max(lo, t-d), min(hi, t+d)
        if lo <= hi:
            if bands and bands[-1][1] == lo:
                bands[-1][1] = hi
            else:
                bands.append([lo, hi])
    return bands


def _scan(phase, window, allowed, period, step):
    at, end = window
    reads, updates = [], []
    for intervals in allowed:
        current = (at-phase)//period
        for lo, hi in intervals:
            tick = phase + max(current, -((phase-lo)//period))*period
            if tick <= hi:
                at = max(at, tick)
                if at > end:
                    return None
                reads.append(str(at))
                updates.append(str(tick))
                at += step
                break
        else:
            return None
    return reads, updates


def _phases(rows, period, step):
    # Two signed transitions per breakpoint, from its left to the point
    # and from the point to its right. Each row contributes zero outside (0,P].
    events = defaultdict(lambda: [0, 0])
    for window, allowed in rows:
        a, b = window
        cuts = {F(0), period}
        for i, bands in enumerate(allowed):
            cuts.update(((a+i*step) % period, (b-i*step) % period))
            cuts.update(t % period for pair in bands for t in pair)
        cuts = sorted(cuts)
        before = 0
        for i, t in enumerate(cuts):
            point = int(t > 0 and _scan(t, window, allowed, period, step) is not None)
            after = int(t < period and _scan(
                (t+cuts[i+1])/2, window, allowed, period, step) is not None)
            events[t][0] += point-before
            events[t][1] += after-point
            before = after

    count = 0
    intervals = []
    for t, changes in sorted(events.items()):
        for j, change in enumerate(changes):
            if count == len(rows) and change:
                intervals[-1].update(end_s=str(t), end_closed=bool(j))
            count += change
            if count == len(rows) and change:
                intervals.append(dict(start_s=str(t), start_closed=not j))
    return intervals


def _signals(history, order, start, end):
    if (not isinstance(history, dict) or history.keys() != {"times_s", "channels_K"}
            or not isinstance(history["times_s"], list)
            or not isinstance(history["channels_K"], dict)
            or history["channels_K"].keys() != set(order)):
        raise ValueError("history needs times_s and channels_K matching the scan")
    times = list(map(_number, history["times_s"]))
    if (len(times) < 2 or any(b <= a for a, b in zip(times, times[1:]))
            or times[0] > start or times[-1] < end):
        raise ValueError("order history knots and cover all possible update times")
    signals = {}
    for name in order:
        signal = history["channels_K"][name]
        if not isinstance(signal, list) or len(signal) != len(times):
            raise ValueError("supply one temperature per knot")
        values = list(map(_number, signal))
        if min(values) <= 0:
            raise ValueError("positive absolute history temperatures required")
        signals[name] = values
    return times, signals


def match(source, windows, columns, order, period, step, error, history):
    times, signals = _signals(history, order, windows[0][0]-period, windows[-1][1])
    rows = [(window, []) for window in windows]
    for name, data in zip(order, columns):
        values = signals[name]
        for ((a, b), allowed), reading in zip(rows, data):
            allowed.append(_bands(times, values, reading, error, a-period, b))

    phases = _phases(rows, period, step)
    result = dict(source=source, phase_intervals=phases, feasible=bool(phases))
    if phases:
        phase = (F(phases[0]["start_s"])+F(phases[0]["end_s"]))/2
        reads, updates = zip(*(_scan(phase, w, h, period, step) for w, h in rows))
        result.update(phase_s=str(phase), order=order, reads_s=list(reads), updates_s=list(updates))
    return result
