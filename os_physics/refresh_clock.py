"""Exact phase sets for a periodic sample-and-hold logger with uncertain read times."""
from collections import deque
from fractions import Fraction as F


def _number(x):
    if type(x) not in (int, float):
        raise ValueError("supply finite numeric times and temperatures")
    return F(str(x))


def _starts(columns, width):
    """Earliest start of a compatible constant block ending at each row."""
    queues = [(deque(), deque()) for _ in columns]
    start = 0
    for j in range(len(columns[0])):
        for col, (small, large) in zip(columns, queues):
            while small and col[small[-1]] >= col[j]:
                small.pop()
            while large and col[large[-1]] <= col[j]:
                large.pop()
            small.append(j)
            large.append(j)
            while col[large[0]]-col[small[0]] > width:
                start = max(start, min(small[0], large[0])+1)
                while small[0] < start:
                    small.popleft()
                while large[0] < start:
                    large.popleft()
        yield start


def _arcs(period, rows):
    # Exclude phases in (upper, earliest] modulo period. Phase zero is P.
    blocked = []
    for earliest, upper in rows:
        if earliest <= upper:
            continue
        if earliest-upper >= period:
            return []
        a, b = upper % period, earliest % period
        if a < b:
            blocked.append((a,b))
        else:
            blocked.extend(((a,period),(F(0),b)))
    end = F(0)
    free = []
    for a,b in sorted(blocked):
        if a > end:
            free.append([str(end), str(a)])
        end = max(end,b)
    if end < period:
        free.append([str(end), str(period)])
    return free


def solve(*, source, period_s, groups, error_K=0, slew_K_s=None,
          max_missed=None, work_limit=2000000):
    """Synchronous columns within a group, shared refresh clock between groups."""
    period, error = map(_number, (period_s, error_K))
    if period <= 0 or error < 0 or not isinstance(source,str) or not source.strip():
        raise ValueError("check period, temperature error and source")
    if not isinstance(groups,dict) or not groups:
        raise ValueError("supply named read groups")
    traces = {}
    signals = {}
    for name,g in groups.items():
        if (not isinstance(name,str) or not name.strip() or not isinstance(g,dict)
                or set(g) != {"windows_s","channels_K"}):
            raise ValueError("name each group and give windows_s and channels_K")
        windows, channels = g["windows_s"], g["channels_K"]
        if (not isinstance(windows,list) or len(windows)<2 or not isinstance(channels,dict)
                or not channels):
            raise ValueError("need at least two windows and one channel")
        columns = []
        for key,values in channels.items():
            if (not isinstance(key,str) or not key.strip() or not isinstance(values,list)
                    or len(values)!=len(windows)):
                raise ValueError("name each channel and match windows")
            columns.append(list(map(_number, values)))
            if min(columns[-1]) <= 0:
                raise ValueError("give positive temperatures in K")
        rows = []
        times = []
        for w,start in zip(windows, _starts(columns,2*error)):
            if not isinstance(w,list) or len(w)!=2:
                raise ValueError("expected closed read windows")
            a,b = map(_number,w)
            if a>b or (rows and a<=rows[-1][1]):
                raise ValueError("read windows must be strictly separated within a group")
            if slew_K_s is not None and a != b:
                raise ValueError("slew constraints require exact read times")
            times.append(a)
            # At phase phi the earliest allowed slot is floor((x-phi)/period).
            # A block starting before start is impossible, so advance by
            # at least one slot relative to row start-1.
            x = max(a,rows[start-1][0]+period) if start else a
            rows.append((max(x,rows[-1][0]) if rows else x,b))
        traces[name] = rows
        signals.update({(name, k): (times, v) for k, v in zip(channels, columns)})
    if max_missed is not None:
        from ._refresh_gaps import search
        return search(source, signals, period, error, _number(slew_K_s), max_missed, work_limit)
    if slew_K_s is not None:
        from ._refresh_slew import fit
        return fit(source, signals, period, error, _number(slew_K_s))
    arcs = _arcs(period, (pair for rows in traces.values() for pair in rows))
    result = dict(source=source, phase_open_closed_s=arcs, feasible=bool(arcs))
    if arcs:
        phase = F(arcs[0][1])
        result.update(phase_s=str(phase), slots={
            name:[(x-phase)//period for x,_ in rows] for name,rows in traces.items()})
    return result
