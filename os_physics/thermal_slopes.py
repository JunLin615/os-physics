"""Bracket attainable hot durations with shared uncertain Hermite knot rates."""
import numpy as np
from scipy.interpolate import CubicHermiteSpline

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
          error_K=0., panels=8, depth=20, guard_K=1e-10):
    """One channel. Every knot rate belongs to both neighboring segments."""
    if type(panels) is not int or panels < 1:
        raise ValueError("positive integer rate panels required")
    common = dict(times_s=times_s, threshold_K=threshold_K, error_K=error_K,
                  rate_error_K_s=rate_error_K_s, depth=depth, guard_K=guard_K)
    base = temperature_duration(temperature_K={"sensor": temperature_K},
                                rates_K_s={"sensor": rates_K_s}, **common)
    times = np.asarray(times_s, float)
    temperatures = np.asarray(temperature_K, float)
    grid = np.asarray(rates_K_s, float)[:, None]+np.linspace(-rate_error_K_s, rate_error_K_s, panels+1)
    result = dict(**common, panels=panels, independent=base["union"])
    for sign, name in ((-1, "minimum"), (1, "maximum")):
        # All temperature basis functions are nonnegative, so their extrema
        # occur at simultaneous extremes. The left slope coefficient is
        # nonnegative and the right one nonpositive within each segment.
        y = temperatures+sign*error_K
        edges = np.empty((len(times)-1, panels+1, panels+1, 2))
        for i, a, b in np.ndindex(edges.shape[:-1]):
            # End rates belong to only one interval. Their best values
            # follow from monotonicity without searching the grid.
            if i == 0 and a != (0 if sign < 0 else panels):
                continue
            if i == len(edges)-1 and b != (panels if sign < 0 else 0):
                continue
            knots = times[i:i+2]
            spline = CubicHermiteSpline(knots, y[i:i+2], [grid[i, a], grid[i+1, b]])
            if sign < 0 and a == 0 and b == panels:
                critical = spline.derivative().roots(extrapolate=False)
                if min(y[i:i+2]) <= 0 or np.any(spline(critical[np.isfinite(critical)]) <= 0):
                    raise ValueError("uncertainty envelope reaches nonpositive Kelvin")
            edges[i, a, b] = exposure(knots, lambda at: [spline(at)], 3,
                                      threshold_K, depth=depth, guard=guard_K)["duration_s"]
        first, last = (0, panels) if sign < 0 else (panels, 0)
        edges[0, :, :, :] = edges[0, first, :, :].copy()
        edges[-1, :, :, :] = edges[-1, :, last, :].copy()[:, None, :]
        # On the grid, each selected edge joins two *actual* shared rates.
        # On cells, use opposite endpoints for adjacent incident edges.
        minimize = sign < 0
        cells = edges[:, :-1, 1:, 0] if minimize else edges[:, 1:, :-1, 1]
        bound, _ = _chain(cells, minimize)
        _, path = _chain(edges[..., int(minimize)], minimize)
        path[0], path[-1] = first, last
        selected = edges[np.arange(len(times)-1), path[:-1], path[1:]].sum(axis=0)
        bracket = [bound, selected[1]] if minimize else [selected[0], bound]
        result[name] = dict(duration_s=list(map(float, bracket)),
                            witness=dict(temperature_K=y.tolist(),
                                         rates_K_s=grid[np.arange(len(times)), path].tolist(),
                                         duration_s=selected.tolist()))
    return result
