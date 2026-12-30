"""Minimum readout error for held samples of rate-limited indications."""

from collections import defaultdict
from fractions import Fraction as F
from math import lcm


def _join(left, right):
    if left is None or right is None:
        return left or right
    (u, i), high, before = left
    low, (v, j), after = right
    return min((u, i), low), max(high, (v, j)), max(before, after, (v-u, i, j))


def _leaf(value, i):
    return (value, i), (value, i), (0, i, i)


class _Rise:
    """Largest forward rise, with point increments as each read drops a slot."""

    def __init__(self, values):
        self.size = 1 << (len(values)-1).bit_length()
        self.nodes = [None]*(2*self.size)
        for i, value in enumerate(values):
            self.nodes[i+self.size] = _leaf(value, i)
        for k in range(self.size-1, 0, -1):
            self.nodes[k] = _join(self.nodes[2*k], self.nodes[2*k+1])

    def increment(self, i, delta):
        k = self.size+i
        self.nodes[k] = _leaf(self.nodes[k][0][0]+delta, i)
        while k > 1:
            k //= 2
            self.nodes[k] = _join(self.nodes[2*k], self.nodes[2*k+1])


def _envelope(slots, values, radius, step):
    # Greatest rate-limited minorant of the upper endpoints.
    v = [y+radius for y in values]
    for i in range(1, len(v)):
        v[i] = min(v[i], v[i-1]+step*(slots[i]-slots[i-1]))
    for i in range(len(v)-2, -1, -1):
        v[i] = min(v[i], v[i+1]+step*(slots[i+1]-slots[i]))
    return list(map(str, v))


def fit(source, signals, period, error, slew):
    if slew < 0:
        raise ValueError("slew_K_s must be nonnegative")
    step = period*slew
    unit = lcm(step.denominator, *(y.denominator for _, values in signals.values() for y in values))
    delta = int(step*unit)
    cuts = defaultdict(list)
    trees = {}
    for key, (times, values) in signals.items():
        slots = [t//period for t in times]
        for i, t in enumerate(times):
            cuts[t % period].append((key, i))
        for sign in (-1, 1):
            trees[key, sign] = _Rise([sign*int(y*unit)-delta*k for k, y in zip(slots, values)])

    best = None
    worst = 0
    feasible = []
    # At a breakpoint the old slots still apply. Advance immediately after.
    cuts.setdefault(F(0), [])
    points = sorted(cuts)
    for lo, hi in zip(points, points[1:]+[period]):
        for key, i in cuts[lo]:
            for sign in (-1, 1):
                trees[key, sign].increment(i, delta)
        (rise, i, j), (key, _) = max((tree.nodes[1][2], index) for index, tree in trees.items())
        radius = F(rise, 2*unit)
        worst = max(worst, radius)
        if best is None or radius < best:
            best, phase = radius, hi
            pair = dict(group=key[0], channel=key[1], rows=[i, j]) if rise else None
        if radius <= error:
            if feasible and feasible[-1][1] == str(lo):
                feasible[-1][1] = str(hi)
            else:
                feasible.append([str(lo), str(hi)])

    witness = {}
    for (group, channel), (times, values) in signals.items():
        slots = [(t-phase)//period for t in times]
        row = witness.setdefault(group, dict(slots=slots, indications_K={}))
        row["indications_K"][channel] = _envelope(slots, values, best, step)
    return dict(source=source, feasible=bool(feasible), phase_open_closed_s=feasible,
                minimum_error_K=str(best), worst_phase_error_K=str(worst), limiting_pair=pair,
                optimal_phase_s=str(phase), optimal_history=witness)
