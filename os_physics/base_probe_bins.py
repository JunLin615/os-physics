"""Projected lower bounds with measured response fractions in disjoint bins."""
from fractions import Fraction as Q

from .base_probe_cap import _integral


def _linear_minimum(weights, low, high):
    """Exact box minimum with one shared unit mass."""
    mass = list(low)
    remaining = 1-sum(mass)
    if remaining < 0 or sum(high) < 1 or any(a > b for a, b in zip(low, high, strict=True)):
        raise ValueError("inconsistent response fractions or density cap")
    for i in sorted(range(len(weights)), key=weights.__getitem__):
        change = min(remaining, high[i]-mass[i])
        mass[i] += change
        remaining -= change
    return sum(a*b for a, b in zip(mass, weights, strict=True))


def _fraction(x, row):
    a, b, c = row
    if x >= c:
        return 1.
    if x <= a:
        return 0.
    if x <= b:
        return ((x-a)/(b-a))*((x-a)/(c-a))
    return 1-((c-x)/(c-a))*((c-x)/(c-b))


def projected_lower(bins, bounds, cap):
    """Bound a normalized area integral of a piecewise affine scalar field.

    Each bin contains (fraction of total area, three vertex values) pairs.
    Bins must partition the domain. bounds gives inclusive *mass* intervals.
    Return a rational lower bound in the same units as the vertex values.
    """
    cap = Q(cap)
    pieces = [[(Q(area), tuple(map(Q, row))) for area, row in group] for group in bins]
    if (not pieces or any(not group for group in pieces) or cap < 1
            or any(a <= 0 or len(row) != 3 for group in pieces for a, row in group)
            or sum(a for group in pieces for a, _ in group) != 1):
        raise ValueError("need a triangular partition with unit total area and cap >= 1")
    low, high = [], []
    for group, (a, b) in zip(pieces, bounds, strict=True):
        if not 0 <= Q(a) <= Q(b) <= 1:
            raise ValueError("need ordered response fractions in [0,1]")
        low.append(Q(a))
        high.append(min(Q(b), cap*sum(w for w, _ in group)))
    _linear_minimum([0]*len(low), low, high)

    # Choose thresholds approximately. The final certificate holds for
    # any finite choice, including ties or an entire constant triangle.
    rows = [[(float(a*cap), sorted(map(float, row))) for a, row in group] for group in pieces]
    left = min(row[0] for group in rows for _, row in group)
    right = max(row[-1] for group in rows for _, row in group)

    def mass(i, t):
        return sum(a*_fraction(t, row) for a, row in rows[i])

    knots = sorted({x for group in pieces for _, row in group for x in row})

    def level(test):
        a, b = left, right
        for _ in range(36):
            t = .5*a+.5*b
            if test(t):
                b = t
            else:
                a = t
        # Snap a jump to the original ordinate instead of letting
        # bisection round a constant triangle into the active set.
        return next((x for x in knots if a <= x <= b), Q(b))

    lower, upper = list(map(float, low)), list(map(float, high))
    common = level(lambda t: sum(min(b, max(a, mass(i, t)))
                                 for i, (a, b) in enumerate(zip(lower, upper, strict=True))) >= 1)
    levels = []
    for i, (a, b) in enumerate(zip(lower, upper, strict=True)):
        proposed = mass(i, float(common))
        if proposed < a or proposed > b:
            target = min(b, max(a, proposed))
            levels.append(level(lambda t: mass(i, t) >= target))
        else:
            levels.append(common)
    loss = sum(w*_integral(row, t) for group, t in zip(pieces, levels, strict=True)
               for w, row in group)
    return _linear_minimum(levels, low, high)-cap*loss


def _balance(values, low, high, total):
    weights = [min(b, max(a, Q(x))) for x, a, b in zip(values, low, high, strict=True)]
    missing = total-sum(weights)
    for i, value in enumerate(weights):
        delta = min(high[i]-value, max(low[i]-value, missing))
        weights[i] += delta
        missing -= delta
        if not missing:
            break
    if missing:
        raise ArithmeticError("infeasible bin total")
    return weights


def _bin_constraints(bins, areas, limits):
    """Rows for the trial LP and a rational feasible reconstruction."""
    import numpy as np

    indices, low, high = zip(*bins, strict=True)
    if sorted(i for ids in indices for i in ids) != list(range(len(areas))):
        raise ValueError("each cell must belong to one response bin")
    matrix = np.zeros((len(bins), len(areas)))
    maxima = []
    for i, (ids, a, b) in enumerate(bins):
        if not ids or not 0 <= a <= sum(areas[j] for j in ids) <= b <= 1:
            raise ValueError("trial bins must admit uniform response")
        matrix[i, list(ids)] = 1.
        maxima.append(min(Q(b), sum(limits[j] for j in ids)))
    minima = list(map(Q, low))

    def repair(proposal):
        totals = _balance(matrix @ proposal, minima, maxima, Q(1))
        weights = [Q(0)]*len(areas)
        for ids, total in zip(indices, totals, strict=True):
            local = _balance([proposal[j] for j in ids], [Q(0)]*len(ids),
                             [limits[j] for j in ids], total)
            for j, w in zip(ids, local, strict=True):
                weights[j] = w
        return weights

    return np.vstack((matrix, -matrix)), np.r_[np.array(maxima, float), -np.array(minima, float)], repair


def _partition_grid(triangles, grid, subdivisions):
    """Intersect detector response cells with a common P1 aperture triangulation."""
    import numpy as np
    from .base_probe_patch import clip, cross

    if not isinstance(grid, dict) or set(grid) != {"u", "v", "mass_bounds"}:
        raise ValueError("response_cells needs u, v and mass_bounds")
    def rational(x):
        try:
            return Q(x)
        except (ZeroDivisionError, TypeError, OverflowError) as exc:
            raise ValueError("expected finite cell coordinates and masses") from exc

    if any(np.ndim(grid[k]) != 1 for k in ("u", "v")):
        raise ValueError("expected two one-dimensional cell axes")
    u, v = [list(map(rational, grid[k])) for k in ("u", "v")]
    for axis in (u, v):
        if not axis or axis[0] != 0 or axis[-1] != 1 or any(a >= b for a, b in zip(axis, axis[1:])):
            raise ValueError("cell coordinates must increase from 0 to 1")
    if np.shape(grid["mass_bounds"]) != (len(u)-1, len(v)-1, 2):
        raise ValueError("give response mass bounds for each u,v cell")
    polygons = [[tuple(map(Q, p)) for p in row["uv"]] for row in triangles]
    sources, weights, pieces, bins, groups = [], [], [], [], []
    for i, right in enumerate(u[1:]):
        for j, top in enumerate(v[1:]):
            left, bottom = u[i], v[j]
            low, high = map(rational, grid["mass_bounds"][i][j])
            area = (right-left)*(top-bottom)
            if not 0 <= low <= area <= high <= 1:
                raise ValueError("cell mass bounds must include the uniform response")
            start = len(pieces)
            cell = [(left, bottom), (right, bottom), (right, top), (left, top)]
            for k, tri in enumerate(polygons):
                poly = clip(tri, cell)
                for m in range(2, len(poly)):
                    points = [poly[0], poly[m-1], poly[m]]
                    fraction = cross(*points)/2
                    if fraction <= 0:
                        continue
                    pieces.append(dict(area=str(fraction), cell=[i, j], source=k,
                                       uv=[list(map(str, p)) for p in points]))
                    for p in points:
                        sources.append(k)
                        weights.append([float(cross(tri[l-2], tri[l-1], p)/cross(*tri))
                                        for l in range(3)])
            if sum(Q(piece["area"]) for piece in pieces[start:]) != area:
                raise ArithmeticError("inconsistent response cell coverage")
            groups.append((range(start, len(pieces)), low, high))
            bins.append((range(start*subdivisions**2, len(pieces)*subdivisions**2), low, high))
    return pieces, bins, groups, np.array(sources), np.array(weights)
