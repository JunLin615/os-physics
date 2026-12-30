"""Limit the peak sensitivity of a calibrated aperture on the unit square."""
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog


def _integral(row, level):
    """Mean positive part of level minus affine field on a triangle."""
    a, b, c = sorted(row)
    if level <= a:
        return 0
    if level >= c:
        return level-(a+b+c)/3
    if level <= b:
        return (level-a)**3/(3*(b-a)*(c-a))
    return level-(a+b+c)/3+(c-level)**3/(3*(c-a)*(c-b))


def _support(values, indices, areas, cap):
    """Lower bound a normalized integral for every density between zero and cap."""
    rows = values[indices]
    lo, hi = float(rows.min()), float(rows.max())
    if cap > 1:
        # Locate an approximate 1/cap quantile, then recheck the
        # resulting dual certificate with exact rational arithmetic.
        a, b, c = np.sort(rows, axis=1).T
        measure = np.asarray(areas, float)
        for _ in range(32):
            middle = .5*lo+.5*hi
            mask = (a < middle) & (middle < c)
            lower, upper = mask & (middle <= b), mask & (middle > b)
            mass = np.asarray(c <= middle, float)
            mass[lower] = ((middle-a[lower])/(b[lower]-a[lower])
                           *((middle-a[lower])/(c[lower]-a[lower])))
            mass[upper] = 1-((c[upper]-middle)/(c[upper]-a[upper])
                             *((c[upper]-middle)/(c[upper]-b[upper])))
            if mass @ measure < 1/cap:
                lo = middle
            else:
                hi = middle
    level = Fraction(hi)
    loss = sum(area*_integral(list(map(Fraction, row)), level)
               for area, row in zip(areas, rows, strict=True))
    return float(level-Fraction(cap)*loss)


def _repair(proposal, limits):
    weights = [min(bound, max(0, Fraction(x))) for bound, x in zip(limits, proposal, strict=True)]
    missing = 1-sum(weights)
    for j, bound in enumerate(limits):
        change = min(bound-weights[j], max(-weights[j], missing))
        weights[j] += change
        missing -= change
        if not missing:
            break
    if sum(weights) != 1 or any(not 0 <= w <= b for w, b in zip(weights, limits, strict=True)):
        raise ArithmeticError("density trial infeasible")
    return weights


def _trial(low, high, areas, cap):
    """Reconstruct a feasible piecewise constant density on the overlap triangles."""
    size, gates = low.shape
    center = .5*low+.5*high
    scale = abs(center).max() or 1.
    objective = np.r_[np.zeros(size), 1.]
    matrix = np.column_stack([np.vstack((center.T, -center.T))/scale, -np.ones(2*gates)])
    limits = [min(Fraction(1), area*Fraction(cap)) for area in areas]
    result = linprog(objective, matrix, np.zeros(2*gates), np.r_[np.ones(size), 0.][None],
                     [1.], bounds=[(0., float(x)) for x in limits]+[(0., None)], method="highs")
    weights, dual = areas, np.zeros(gates)
    if result.success:
        weights = _repair(result.x[:-1], limits)
        first, second = np.split(result.ineqlin.marginals, 2)
        dual = second-first
    interval = np.stack([np.asarray(weights, float) @ values for values in (low, high)], axis=1)
    return dict(peak_upper_m=float(abs(interval).max()), residuals_m=interval.tolist(),
                triangle_mass=[str(x) for x in weights], support=dual.tolist(),
                lp_success=bool(result.success))


def _partition(n):
    """Barycentric subtriangles of equal area, in integer units of 1/n."""
    pieces = []
    for i in range(n):
        for j in range(n-i):
            k = n-i-j
            a, b = [i+1, j, k-1], [i, j+1, k-1]
            pieces.append([[i, j, k], a, b])
            if k > 1:
                pieces.append([b, a, [i+1, j+1, k-2]])
    return np.array(pieces)


def bounded_fit(delays, samples, curvature, extra, observed, triangles, cap, n, unrestricted):
    from .base_probe_calibration import _mode_pair

    indices = np.array([row["indices"] for row in triangles])
    areas = [Fraction(row["area"]) for row in triangles]

    partition = _partition(n)
    means = partition.mean(1)/n
    masses = [a/n**2 for a in areas for _ in range(n**2)]

    def average(values):
        return (means @ values[indices]).reshape(-1, len(observed))

    def fit(pairs, bending, baseline):
        if any(pair is None for pair in pairs):
            return dict(status="inconsistent tail bounds")
        low, high = np.asarray(pairs).transpose(1, 2, 0, 3)-observed
        if not np.isfinite((low, high)).all():
            raise ArithmeticError("nonfinite density residuals")
        trials = [_trial(average(a), average(b), masses, cap)
                  for a, b in zip(low, high, strict=True)]
        witness = min(range(len(trials)), key=lambda j: trials[j]["peak_upper_m"])
        limit = trials[witness]["peak_upper_m"]
        floors = []
        for i, step in enumerate(np.diff(delays)):
            margin = step**2*bending/8
            floor = baseline["interval_lower_m"][i]
            if not np.isfinite(margin).all():
                raise ArithmeticError("nonfinite density allowance")
            for trial in trials[i:i+2]:
                direction = np.asarray(trial["support"])
                direction /= np.linalg.norm(direction, 1) or 1.
                ends = np.where(direction < 0, high[i:i+2], low[i:i+2])
                values = ends @ direction-margin @ abs(direction)
                floor = max(floor, min(_support(row, indices, areas, cap) for row in values))
            floors.append(floor)
        if min(floors) > limit:
            raise ArithmeticError("inconsistent density cap bracket")
        return dict(status="bounded", delay_s=float(delays[witness]), witness=trials[witness],
                    minimum_peak_m=[min(floors), limit], interval_lower_m=floors)

    result = dict(cap=cap, observed_change_m=observed.tolist(), subdivisions=n,
                  subtriangles=partition.tolist(),
                  retained=fit([[p["predicted_m"]]*2 for p in samples], np.asarray(curvature),
                               unrestricted["retained"]))
    if extra:
        result["all_modes"] = fit([_mode_pair(p) for p in samples], np.add(curvature, extra),
                                  unrestricted["all_modes"])
    return result
