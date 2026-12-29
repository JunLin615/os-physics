"""Bracket attainable hot durations with shared uncertain Hermite knot rates."""
import numpy as np
from scipy.interpolate import CubicHermiteSpline, PPoly

from .polynomial_exposure import exposure, temperature_duration


def _chain(cost, minimize):
    """Best path on a layered graph with a rate or a rate cell per vertex."""
    pick = np.argmin if minimize else np.argmax
    value = np.zeros(cost.shape[1])
    parents = []
    for edge in cost:
        candidates = value[:, None] + edge
        prev = pick(candidates, axis=0)
        parents.append(prev)
        value = candidates[prev, np.arange(len(prev))]
    path = [int(pick(value))]
    for prev in reversed(parents):
        path.append(int(prev[path[-1]]))
    return float(value[path[0]]), path[::-1]


def solve(times_s, temperature_K, rates_K_s, threshold_K, rate_error_K_s, *,
          error_K=0., panels=8, depth=20, guard_K=1e-10, rate_groups=None,
          max_edges=1000000):
    """Bracket union duration for one record or a mapping of records.

    A single additive rate error per knot is shared within each group and
    neighboring segments. Temperature errors may vary independently.
    """
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer rate panels required")
    common = dict(times_s=times_s, threshold_K=threshold_K, error_K=error_K,
                  rate_error_K_s=rate_error_K_s, depth=depth, guard_K=guard_K)
    named = isinstance(temperature_K, dict)
    records = temperature_K if named else {"sensor": temperature_K}
    rates = rates_K_s if named else {"sensor": rates_K_s}
    if rates is None:
        raise ValueError("expected knot rates")
    base = temperature_duration(temperature_K=records, rates_K_s=rates, **common)
    times = np.asarray(times_s, float)
    temperatures = np.asarray(list(records.values()), float).T
    nominal = np.asarray([rates[k] for k in records], float).T
    groups = [0]*len(records)
    if rate_groups is not None:
        if (not named or not isinstance(rate_groups, dict) or rate_groups.keys() != records.keys()
                or any(not isinstance(g, str) or not g.strip() for g in rate_groups.values())):
            raise ValueError("map each named channel to a nonempty rate group")
        lookup = {g: i for i, g in enumerate(dict.fromkeys(rate_groups.values()))}
        groups = [lookup[rate_groups[k]] for k in records]
    dimension = max(groups)+1
    if type(max_edges) is not int or max_edges < 1:
        raise ValueError("max_edges must be a positive integer")
    # At fixed first and last slopes only interior knots require a grid.
    if rate_error_K_s == 0 or len(times) == 2:
        panels_used = 1
        dimension, groups = 1, [0]*len(records)
    else:
        panels_used = panels
    size = (panels_used+1)**dimension
    if rate_groups is not None and (len(times)-1)*size**2 > max_edges:
        raise ValueError("rate grid exceeds max_edges, reduce panels or raise the edge budget")
    shape = (panels_used+1,)*dimension
    offsets = np.linspace(-rate_error_K_s, rate_error_K_s, panels_used+1)
    coordinates = np.indices(shape).reshape(dimension, size).T
    grid = nominal[:, None, :]+offsets[coordinates[:, groups]]
    # Opposite corners of every Cartesian cell, in the same cell order.
    lower = np.flatnonzero((coordinates < panels_used).all(axis=1))
    upper = np.flatnonzero((coordinates > 0).all(axis=1))
    high = size-1

    def serialize(matrix):
        return dict(zip(records, matrix.T.tolist())) if named else matrix[:, 0].tolist()

    result = dict(**common, panels=panels, independent=base["union"])
    if named:
        result["rate_model"] = "common additive error per knot"
    if rate_groups is not None:
        result.update(rate_model="one additive error per group and knot", rate_groups=rate_groups.copy())
    for sign, name in ((-1, "minimum"), (1, "maximum")):
        # All temperature basis functions are nonnegative, so their extrema
        # occur at simultaneous extremes. The left slope coefficient is
        # nonnegative and the right one nonpositive within each segment.
        y = temperatures+sign*error_K
        edges = np.empty((len(times)-1, size, size, 2))
        for i, a, b in np.ndindex(edges.shape[:-1]):
            # End rates belong to only one interval. Their best values
            # follow from monotonicity without searching the grid.
            if i == 0 and a != (0 if sign < 0 else high):
                continue
            if i == len(edges)-1 and b != (high if sign < 0 else 0):
                continue
            knots = times[i:i+2]
            spline = CubicHermiteSpline(knots, y[i:i+2], [grid[i, a], grid[i+1, b]])
            if sign < 0 and a == 0 and b == high:
                if np.min(y[i:i+2]) <= 0:
                    raise ValueError("uncertainty envelope reaches nonpositive Kelvin")
                # Scalar solves avoid lost coincident roots in vector PPoly.
                for j in range(len(records)):
                    curve = PPoly(spline.c[:, :, j], knots)
                    roots = curve.derivative().roots(extrapolate=False)
                    if np.any(curve(roots[np.isfinite(roots)]) <= 0):
                        raise ValueError("uncertainty envelope reaches nonpositive Kelvin")
            edges[i, a, b] = exposure(knots, lambda at: spline(at).T, 3,
                                      threshold_K, depth=depth, guard=guard_K)["duration_s"]
        first, last = (0, high) if sign < 0 else (high, 0)
        edges[0, :, :, :] = edges[0, first, :, :].copy()
        edges[-1, :, :, :] = edges[-1, :, last, :].copy()[:, None, :]
        # On the grid, each selected edge joins two *actual* shared rates.
        # On cells, use opposite endpoints for adjacent incident edges.
        minimize = sign < 0
        left, right = (lower, upper) if minimize else (upper, lower)
        cells = edges[:, left[:, None], right, int(not minimize)]
        bound, _ = _chain(cells, minimize)
        _, path = _chain(edges[..., int(minimize)], minimize)
        path[0], path[-1] = first, last
        selected = edges[np.arange(len(times)-1), path[:-1], path[1:]].sum(axis=0)
        bracket = [bound, selected[1]] if minimize else [selected[0], bound]
        result[name] = dict(duration_s=list(map(float, bracket)),
                            witness=dict(temperature_K=serialize(y),
                                         rates_K_s=serialize(grid[np.arange(len(times)), path]),
                                         duration_s=selected.tolist()))
    return result
