"""Recover possible read times for a periodic Boolean acquisition flag."""


def _interval(row):
    if (not isinstance(row, list) or len(row) != 2 or any(type(i) is not int for i in row)
            or not 0 <= row[0] <= row[1]):
        raise ValueError("use ordered nonnegative integer microsecond pairs")
    return row


def solve(*, period_us, latency_us, clear_us, readings_us=None):
    """Tick zero starts the first row. Interrupts through each clear are lost."""
    p = period_us
    if type(p) is not int or p <= 0:
        raise ValueError("use a positive integer period in microseconds")
    if not isinstance(latency_us, list) or not latency_us:
        raise ValueError("supply one latency interval per row")
    n = len(latency_us)
    if readings_us is None:
        readings_us = [None]*n
    if (not isinstance(readings_us, list) or len(readings_us) != n or
            not isinstance(clear_us, list) or len(clear_us) != n-1):
        raise ValueError("supply one check per row and one clear interval per gap")
    latency = list(map(_interval, latency_us))
    clear = list(map(_interval, clear_us))
    checks = [None if a is None else _interval(a) for a in readings_us]
    windows = [None]*n
    ends = [None]*(n-1)
    # Project all suffix constraints back onto each read and its trigger tick.
    lo, hi = 0, None
    for i in reversed(range(n)):
        if i < n-1:
            a, b = clear[i]
            lo = max(0, p*(lo-1))
            hi = None if hi is None else p*hi-1
            ends[i] = lo, hi
            lo = max(0, lo-b)
            hi = None if hi is None else hi-a
        if checks[i] is not None:
            lo = max(lo, checks[i][0])
            hi = checks[i][1] if hi is None else min(hi, checks[i][1])
        if hi is not None and lo > hi:
            return dict(feasible=False)
        windows[i] = lo, hi
        a, b = latency[i]
        lo = max(0, (lo-b+p-1)//p)
        hi = None if hi is None else (hi-a)//p
        if hi is not None and lo > hi:
            return dict(feasible=False)
    if lo > 0:
        return dict(feasible=False)

    def trace(late):
        ticks, reads, clears = [0], [], []
        def choose(start, delay, window):
            a, b = delay
            lo, hi = window
            if late:
                return start+b if hi is None else min(hi, start+b)
            return max(lo, start+a)

        for i in range(n):
            read = choose(ticks[-1]*p, latency[i], windows[i])
            reads.append(read)
            if i < n-1:
                end = choose(read, clear[i], ends[i])
                clears.append(end)
                ticks.append(end//p+1)
        return dict(ticks=ticks, read_us=reads, cleared_us=clears, lost=ticks[-1]+1-n)
    return dict(feasible=True, earliest=trace(False), latest=trace(True))
