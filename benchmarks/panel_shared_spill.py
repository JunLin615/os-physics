"""Outer pulse fit with one relocated heater energy history per hypothesis."""
from fractions import Fraction as F
from itertools import permutations

from os_physics.panel_partition import _range
from .panel_heater_spill import spill_integral, spill_levels
from .panel_many import optimize


def segments(ages, peak, windows):
    """Split physical windows at all causal cutoffs. Return end, cap and capacity (J)."""
    ages = sorted(set(map(F, ages)))
    if not ages or ages[0] < 0 or peak <= 0:
        raise ValueError("need causal ages and a positive normalized power cap")
    windows = tuple(windows)
    spill_levels(0, peak, windows)
    for start, end, scale in windows:
        a, power = F(start), F(peak)*F(scale)
        for age in ages:
            b = min(age, F(end))
            if b > a and power:
                yield b, power, power*(b-a)/10
                a = b


def shared_margin(fixed, split_rows, times, ages, costs, peak, windows, energy_J, divisions,
                  holdout_s=None):
    """Lower bound extra K per reading. Input rows include independent spill costs."""
    energy = F(energy_J)
    if energy <= 0 or type(divisions) is not int or divisions < 1:
        raise ValueError("need positive energy and tangent divisions")
    bins = [list(segments(row, peak, windows)) for row in ages]
    groups = list(permutations((0, 0, 1, 1), 2))
    if (len(bins) != 2 or len(split_rows) != len(groups)*len(times)
            or any(v[-1] for v, _ in [*fixed, *split_rows])):
        raise ValueError("expected two hypotheses on two grids and a free final coefficient")
    width = len(fixed[0][0])-1
    # Allocate fractions of the total energy to physical intervals. A second
    # set of variables bounds the fraction of each independent error radius.
    size = width+sum(map(len, bins))+2*len(times)+1
    rows = [(v[:-1]+[0]*(size-width), rhs) for v, rhs in fixed]
    indices = {}
    pos = width
    for i, intervals in enumerate(bins):
        budget = [0]*size
        for k, (_, _, capacity) in enumerate(intervals):
            budget[pos+k] = 1
            vec = [0]*size
            vec[pos+k] = 1
            rows.append((vec, min(1, capacity/energy)))
            rows.append(([-x for x in vec], 0))
        rows.append((budget, 1))
        for j, age in enumerate(ages[i]):
            idx = indices[i, j] = pos+len(intervals)+j
            vec = [0]*size
            vec[idx] = 1
            rows.append((vec, 1))
            rows.append(([-x for x in vec], 0))
            total = spill_integral(spill_levels(age, peak, windows), energy)
            if total:
                # sqrt(x) <= (x/a+a)/2 where x is the allocated causal
                # squared-load integral divided by its independent maximum.
                for n in range(1, divisions+1):
                    a = F(n, divisions)
                    tangent = vec.copy()
                    for k, (end, power, _) in enumerate(intervals):
                        if end <= age:
                            tangent[pos+k] = -5*energy*power/(a*total)
                    rows.append((tangent, a/2))
        pos += len(intervals)+len(times)
    targets = set(times if holdout_s is None else holdout_s)
    if not targets or not targets <= set(times):
        raise ValueError("expected nonempty target times within the schedule")
    for r, (v, rhs) in enumerate(split_rows):
        q, j = divmod(r, len(times))
        vec = v[:-1]+[0]*(size-width)
        vec[-1] = -2 if times[j] in targets else 0
        for i in groups[q]:
            vec[indices[i, j]] -= costs[i][j]
            rhs -= costs[i][j]
        rows.append((vec, rhs))
    fit = optimize(rows, 128)
    result = dict(tangent_divisions=divisions, bins_per_model=list(map(len, bins)))
    if fit is None:
        return dict(result, unresolved="infeasible or no verified shared energy optimum")
    return dict(result, extra_radius_K=_range([fit[-1]]), conditionally_separated=fit[-1] > 0)
