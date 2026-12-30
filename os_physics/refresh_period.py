"""Necessary refresh period bounds from changes in regularly read thermometer channels."""
from fractions import Fraction as F
import math


def _data(edges, optional):
    if type(edges) is not int or edges < 1:
        raise ValueError("positive edge count required")
    allowed = set(optional)
    if any(type(j) is not int or not 1 <= j <= edges for j in allowed):
        raise ValueError("edge outside the sample history")
    return edges, allowed, sum(1 << j for j in allowed)


def _compatible(bands, start, end):
    """Existence of one held value plus bounded drift through inclusive rows."""
    values, error, step = bands
    lo, hi = values[start]-error, values[start]+error
    for j in range(start+1,end+1):
        lo = max(lo-step, values[j]-error)
        hi = min(hi+step, values[j]+error)
        if lo > hi:
            return False
    return True


def _paths(edges, allowed, bits, p, charge=lambda amount: None, bands=None):
    if p >= edges or (len(allowed) == edges and
                      (p >= 2 or bands is None or _compatible(bands, 0, edges))):
        yield F(p), F(p+1), None
        return
    # Misses have spacing q in [p,p+1) before taking integer bins.
    # Screen impossible paths with only the two allowed integer jumps.
    mask = (1 << (p+2))-1
    path = bits & mask
    if not path:
        return
    while path and path.bit_length() <= edges-p:
        path = ((path | (path << 1)) << p) & bits
    if not path:
        return
    stack = [([j], F(p), F(p+1)) for j in range(1, p+2) if j in allowed]
    while stack:
        history, lo, hi = stack.pop()
        charge(len(history))
        n = len(history)
        last = history[-1]
        if last+p+1 > edges:
            # Final miss count n imposes d+nq >= edges.
            end = max(lo, F(edges, n+1),
                      *(F(edges-j, n-i) for i, j in enumerate(history)))
            if end < hi:
                yield end, hi, history
        for j in (last+p, last+p+1):
            if j not in allowed:
                continue
            if bands is not None and j == last+1:
                start = last-1
                for edge in reversed(history[:-1]):
                    if edge != start:
                        break
                    start -= 1
                if not _compatible(bands, start, j):
                    continue
            # j-1 <= d+nq < j. Pair both bounds with all previous
            # bounds on d and with 0 <= d < q.
            lower = max(lo, F(j-1, n+1))
            upper = min(hi, F(j, n))
            for i, k in enumerate(history):
                lower = max(lower, F(j-k-1, n-i))
                upper = min(upper, F(j-k+1, n-i))
                if lower >= upper:
                    break
            else:
                stack.append(([*history, j], lower, upper))


def shared(channels, interval=F(1, 5), work_limit=None, bands=None, accept=None):
    """One common period. Retain a feasible open interval and missed edges for each phase."""
    data = [_data(n, opts) for n, opts in channels]
    if not data:
        raise ValueError("at least one channel required")
    steps = 0

    def charge(count):
        nonlocal steps
        steps += count
        if work_limit is not None and steps > work_limit:
            raise ArithmeticError("refresh search exceeded work_limit, shorten the record or raise the limit")

    for p in range(1, max(row[0] for row in data)+1):
        bounds = [(F(p), F(p+1))]
        choices = []
        for index, row in enumerate(data):
            paths = list(_paths(*row, p, charge, None if bands is None else bands[index]))
            if accept is not None:
                if len(row[1]) == row[0]:
                    raise ValueError("path filtering needs at least one required refresh per channel")
                paths = [path for path in paths if accept(index, path[2] or [])]
            choices.append(paths)
            intervals = sorted(set((lo, hi) for lo, hi, _ in paths))
            common = []
            for a, b in bounds:
                charge(len(intervals))
                for lo, hi in intervals:
                    left, right = max(a, lo), min(b, hi)
                    if left < right:
                        if common and left < common[-1][1]:
                            common[-1] = common[-1][0], max(common[-1][1], right)
                        else:
                            common.append((left, right))
            bounds = common
            if not bounds:
                break
        if bounds:
            lo, hi = bounds[0]
            q = (lo+hi)/2
            misses, phases = [], []
            for (n, _, _), paths in zip(data, choices):
                selected = next(m for a, b, m in paths if a < q < b)
                if selected is None:
                    selected = [] if q > n else [int(k*q)+1 for k in range(int(n/q)+1) if k*q < n]
                lower = max([F(0), n-len(selected)*q]+[j-1-i*q for i,j in enumerate(selected)])
                upper = min([q]+[j-i*q for i,j in enumerate(selected)])
                if lower >= upper:
                    raise ArithmeticError("inconsistent missed-update phase")
                phases.append(str((lower+upper)/2))
                misses.append(selected)
            return dict(period_sup_s=float(interval*lo/(lo-1)) if lo > 1 else None,
                        spacing_inf=str(lo), example_spacing=str(q), example_first=phases,
                        example_misses=misses)
    raise ArithmeticError("no shared interval found")


def solve(*, source, channels_K, interval_s, error_K=0., correction_K_s=0., work_limit=2000000,
          whole_holds=False):
    """Bound one periodic refresh interval with independent phases and exact read intervals."""
    def decimal(x):
        if type(x) not in (float, int) or not math.isfinite(x):
            raise ValueError("finite number required")
        return F(str(x))

    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the instrument and clock assumptions")
    if not isinstance(channels_K, dict) or not channels_K or not all(
            isinstance(key, str) and key.strip() for key in channels_K):
        raise ValueError("name at least one temperature record")
    interval, error, rate = map(decimal, (interval_s, error_K, correction_K_s))
    if (interval <= 0 or min(error, rate) < 0 or type(work_limit) is not int or work_limit < 1):
        raise ValueError("check interval, error, correction rate and work limit")
    threshold = 2*error+interval*rate
    if type(whole_holds) is not bool:
        raise ValueError("whole_holds must be boolean")
    channels, required, bands = [], {}, []
    for name, record in channels_K.items():
        if not isinstance(record, list) or len(record) < 2:
            raise ValueError("need at least two temperature readings per channel")
        t = list(map(decimal, record))
        if min(t) <= 0:
            raise ValueError("supply temperatures in kelvin")
        allowed = [j for j in range(1,len(t)) if abs(t[j]-t[j-1]) <= threshold]
        channels.append((len(t)-1, allowed))
        bands.append((t, error, interval*rate))
        required[name] = len(t)-1-len(allowed)
    result = shared(channels, interval, work_limit, bands if whole_holds else None)
    lo = F(result["spacing_inf"])
    q = F(result["example_spacing"])
    output = dict(source=source, required_edges=required, change_threshold_K=float(threshold),
                period_sup_s=result["period_sup_s"],
                exact_sup_s=str(interval*lo/(lo-1)) if lo > 1 else None,
                example_period_s=str(interval*q/(q-1)), example_spacing_ticks=str(q),
                schedules={name: dict(first_skip_ticks=start, skipped_edges=edges)
                           for name,start,edges in zip(channels_K, result["example_first"],
                                                      result["example_misses"])})

    if whole_holds:
        output["whole_holds"] = True
    return output
