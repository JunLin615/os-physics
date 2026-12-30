"""Periodic bank missing common updates while the underlying indications evolve."""

from collections import defaultdict
from fractions import Fraction as F
from math import lcm

from ._refresh_slew import _envelope


def _contains(a, b):
    return all(x <= u and y >= v for (x, y), (u, v) in zip(a, b))


def _advance(previous, change, bounds):
    box = []
    for (lo, hi), (left, right) in zip(previous, bounds):
        lo, hi = max(lo-change, left), min(hi+change, right)
        if lo > hi:
            return None
        box.append((lo, hi))
    return box


def _path(occupied, initial, step, missed, budget):
    # State = last retained tick, with a frontier of (lost count,
    # reachable product of indication intervals, chain of predecessors).
    frontier = {None: [(0, initial, None)]}
    last = None
    for k, bounds in sorted(occupied.items()):
        updated = {}
        for q in range(k, k-missed-1, -1):
            keep = []
            for p, candidates in frontier.items():
                budget[0] -= 1
                if budget[0] < 0:
                    raise ArithmeticError("refresh path search exceeded work_limit")
                if p is not None and q <= last and q != p:
                    continue
                gap = k-last if p == q else k-q
                for cost, before, trace in candidates:
                    budget[0] -= len(keep)+1
                    if budget[0] < 0:
                        raise ArithmeticError("refresh path search exceeded work_limit")
                    box = _advance(before, (q-p)*step if p is not None else 0, bounds)
                    if box is None:
                        continue
                    total = cost+gap
                    if any(c <= total and _contains(other, box) for c, other, _ in keep):
                        continue
                    keep = [(c, other, chain) for c, other, chain in keep
                            if c < total or not _contains(box, other)]
                    keep.append((total, box, (k, q, trace)))
            if keep:
                updated[q] = keep
        if not updated:
            return None
        frontier, last = updated, k
    cost, _, trace = min((v for choices in frontier.values() for v in choices),
                         key=lambda row: row[0])
    path = {}
    while trace is not None:
        k, q, trace = trace
        path[k] = q
    return cost, path


def search(source, signals, period, error, slew, missed, work_limit):
    if (slew < 0 or type(missed) is not int or missed < 0 or
            type(work_limit) is not int or work_limit < 1):
        raise ValueError("require nonnegative slew and integer max_missed, positive work_limit")
    step = period*slew
    unit = lcm(step.denominator, error.denominator,
               *(v.denominator for _, values in signals.values() for v in values))
    width = int(unit*error)
    rows = []
    cuts = {F(0), period}
    for index, (times, values) in enumerate(signals.values()):
        for t, y in zip(times, values):
            k, remainder = divmod(t, period)
            cuts.add(remainder)
            rows.append((k, remainder, index, int(y*unit)))
    # A common clamp to the observed range enlarged by the error cannot
    # increase slew or exclude any compatible observation.
    initial = [(0, max(v for _, _, _, v in rows)+width)]*len(signals)
    best = None
    phases = []
    budget = [work_limit]
    cuts = sorted(cuts)
    for lo, hi in zip(cuts, cuts[1:]):
        budget[0] -= len(rows)
        if budget[0] < 0:
            raise ArithmeticError("refresh path search exceeded work_limit")
        occupied = defaultdict(initial.copy)
        for k, r, index, value in rows:
            slot = k-(r < hi)
            if slot not in occupied:
                budget[0] -= len(initial)
                if budget[0] < 0:
                    raise ArithmeticError("refresh path search exceeded work_limit")
            bounds = occupied[slot]
            a, b = bounds[index]
            bounds[index] = max(a, value-width), min(b, value+width)
        result = _path(occupied, initial, int(step*unit), missed, budget)
        if result is None:
            continue
        if phases and phases[-1][1] == str(lo):
            phases[-1][1] = str(hi)
        else:
            phases.append([str(lo), str(hi)])
        if best is None or result[0] < best:
            best, path = result
            phase = hi
    output = dict(source=source, feasible=bool(phases), phase_open_closed_s=phases)
    if phases:
        witness = {}
        for (group, channel), (times, values) in signals.items():
            slots = [path[(t-phase)//period] for t in times]
            row = witness.setdefault(group, dict(slots=slots, indications_K={}))
            row["indications_K"][channel] = _envelope(slots, values, error, step)
        output.update(minimum_missed=best, phase_s=str(phase), history=witness)
    return output
