"""Outer pulse fit with one relocated heater energy history per hypothesis."""
from fractions import Fraction as F
from itertools import permutations
from math import isqrt

from os_physics.panel_partition import _range
from .panel_heater_spill import spill_integral, spill_levels
from .panel_many import dot, optimize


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
                  holdout_s=None, *, observed=None, retained_only=False, pairs="all"):
    """Lower bound extra K per reading. Input rows include independent spill costs."""
    energy = F(energy_J)
    if energy <= 0 or type(divisions) is not int or divisions < 1:
        raise ValueError("need positive energy and tangent divisions")
    windows = tuple(windows)
    bins = [list(segments(row, peak, windows)) for row in ages]
    # Predictions are ordered by hypothesis and then by grid.
    groups = list(permutations(range(4), 2))
    if pairs not in ("all", "same_grid", "same_hypothesis", "either"):
        raise ValueError("unknown prediction pair selection")
    if pairs != "all" and not retained_only:
        raise ValueError("pair selection applies only to retained comparisons")
    if (len(bins) != 2 or len(split_rows) != len(groups)*len(times)
            or any(v[-1] for v, _ in [*fixed, *split_rows])):
        raise ValueError("expected two hypotheses on two grids and a free final coefficient")
    width = len(fixed[0][0])-1
    # Allocate fractions of the total energy to physical intervals. A second
    # set of variables bounds the fraction of each independent error radius.
    size = width+sum(map(len, bins))+2*len(times)+1
    rows = [(v[:-1]+[0]*(size-width), rhs) for v, rhs in fixed]
    indices, roots = {}, {}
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
                roots[idx] = [(pos+k, 10*energy*power/total)
                              for k, (end, power, _) in enumerate(intervals) if end <= age]
                # sqrt(x) <= (x/a+a)/2 where x is the allocated causal
                # squared-load integral divided by its independent maximum.
                for n in range(1, divisions+1):
                    a = F(n, divisions)
                    tangent = vec.copy()
                    for k, ratio in roots[idx]:
                        tangent[k] = -ratio/(2*a)
                    rows.append((tangent, a/2))
        pos += len(intervals)+len(times)
    targets = set(times if holdout_s is None else holdout_s)
    if not targets or not targets <= set(times):
        raise ValueError("expected nonempty target times within the schedule")
    if retained_only and (observed is not None or targets == set(times)):
        raise ValueError("need nonempty retained times without specified observations")
    training_start = len(rows)
    retained_times, retained_pairs = [], []
    for r, (v, rhs) in enumerate(split_rows):
        q, j = divmod(r, len(times))
        if (observed is not None or retained_only) and times[j] in targets:
            continue
        left, right = groups[q]
        same_grid = left % 2 == right % 2
        same_hypothesis = left//2 == right//2
        if ((pairs == "same_grid" and not same_grid)
                or (pairs == "same_hypothesis" and not same_hypothesis)
                or (pairs == "either" and not (same_grid or same_hypothesis))):
            continue
        vec = v[:-1]+[0]*(size-width)
        vec[-1] = -2 if retained_only or times[j] in targets else 0
        for prediction in groups[q]:
            i = prediction//2
            vec[indices[i, j]] -= costs[i][j]
            rhs -= costs[i][j]
        rows.append((vec, rhs))
        if retained_only or not vec[-1]:
            retained_times.append(times[j])
            retained_pairs.append((left, right))
    result = dict(tangent_divisions=divisions, bins_per_model=list(map(len, bins)))

    diagnostic = None

    def retained_conflict():
        # Drop all held rows. Add a common radius only to retained pair
        # differences, leaving calibration and energy constraints intact.
        retained = [(v[:-1]+[-2], b) for v, b in rows[training_start:] if not v[-1]]
        phase = rows[:training_start]+retained
        verified = optimize(phase, 128, with_dual=True)
        if verified is None or verified[0][-1] <= 0:
            return {}
        x, weights = verified
        # On deleting the new column the dual annihilates every variable.
        # Its weighted RHS is negative even without any holdout constraints.
        rhs_sum = sum(w*phase[i][1] for i, w in weights.items())
        if rhs_sum != -x[-1]:
            raise ArithmeticError("inconsistent retained dual margin")
        support = sorted({retained_times[i-training_start] for i in weights if i >= training_start})
        return dict(retained_conflict=dict(tangent_radius_K=_range([x[-1]]),
                                            weighted_rhs_K=str(rhs_sum), times_s=support,
                                            dual=[(i, str(w)) for i, w in sorted(weights.items())]))

    def solve(extra):
        nonlocal diagnostic
        fit = optimize(rows+extra, 128, with_dual=retained_only)
        if retained_only:
            if fit is None:
                return dict(unresolved="no verified retained optimum")
            fit, weights = fit
        if fit is None:
            if diagnostic is None:
                diagnostic = retained_conflict() if retained_times else {}
            return dict(unresolved="infeasible or no verified shared energy optimum", **diagnostic)
        answer = dict(extra_radius_K=_range([fit[-1]]), conditionally_separated=fit[-1] > 0)
        if retained_only:
            support = []
            for i, weight in sorted(weights.items()):
                if i >= training_start:
                    k = i-training_start
                    left, right = retained_pairs[k]
                    support.append(dict(time_s=retained_times[k], left=left, right=right,
                                        row=i, weight=str(weight)))
            answer.update(pair_support=support, retained_s=sorted(set(retained_times)),
                          support_s=sorted({retained_times[i-training_start]
                                            for i in weights if i >= training_start}),
                          dual=[(i, str(w)) for i, w in sorted(weights.items())])
        # Keep the verified calibration and allocated energies. Shrink
        # each radius to a feasible fraction of the square-root envelope.
        feasible = fit.copy()
        for idx, terms in roots.items():
            square = sum(fit[k]*ratio for k, ratio in terms)
            lower = F(isqrt(square*10**36//1), 10**18)
            feasible[idx] = min(feasible[idx], lower)
        gap = F(0)
        for v, rhs in rows[training_start:]+extra:
            excess = dot(v, feasible)-rhs
            if excess > 0:
                if not v[-1]:
                    return dict(answer, root_upper_unresolved="retained fit lost on radius contraction")
                gap = max(gap, excess/(-v[-1]))
        return dict(answer, root_model_K=_range([fit[-1], fit[-1]+gap]),
                    root_gap_upper_K=_range([gap])[1])

    if observed is None:
        return dict(result, **solve([]))

    # Replace all free held-out pair differences with signed residuals
    # at supplied temperatures. The same bins also govern retained rows.
    values, predictions, radii = observed
    if targets != set(values) or len(predictions) != 4 or len(radii) != 2:
        raise ValueError("expected both model grids and matching withheld observations")
    residuals = [[], []]
    for k, grid in enumerate(predictions):
        i = k//2
        for j, (t, v, radius) in enumerate(zip(times, grid, radii[i], strict=True)):
            if t not in targets:
                continue
            if v[-1] or not 0 <= radius < float("inf"):
                raise ValueError("need a free objective and nonnegative finite error")
            for s in (-1, 1):
                vec = [s*x for x in v[:-1]]+[0]*(size-width)
                vec[-1] = -1
                vec[indices[i, j]] = -costs[i][j]
                rhs = F(radius)-costs[i][j]+s*F(values[t])
                residuals[i].append((vec, rhs))
    return dict(result, observed_change_K=[dict(time_s=t, value_K=x) for t, x in values.items()],
                by_hypothesis=[solve(group) for group in residuals],
                together=solve(residuals[0]+residuals[1]))
