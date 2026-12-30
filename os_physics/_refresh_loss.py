"""Common lost refreshes at fixed per-channel read slots."""
from .refresh_clock import _starts


def losses(columns, slots, error):
    """Tick k updates all channels or none. The first observed state is free."""
    intervals = set()
    for values, read in zip(columns, slots, strict=True):
        for j, start in enumerate(_starts([values], 2*error)):
            if start:
                lo, hi = read[start-1]+1, read[j]
                if lo > hi:
                    raise ArithmeticError("witness has an incompatible hold")
                intervals.add((hi, lo))
    # The next interval not hit by a chosen endpoint is disjoint from
    # all those that forced a choice. Their count is also a lower bound.
    selected = []
    forced = []
    for hi, lo in sorted(intervals):
        if lo == hi:
            forced.append(hi)
        if not selected or selected[-1] < lo:
            selected.append(hi)
    first = min(read[0] for read in slots)
    last = max(read[-1] for read in slots)
    return dict(initial_slot=first, final_slot=last, forced_ticks=forced,
                minimum_kept_ticks=selected, maximum_lost_count=last-first-len(selected))
