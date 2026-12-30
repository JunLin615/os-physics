"""Exact residual ellipsoids for small frictionless penalty systems."""
from .elastic_roundoff import _number, _dot, _solve


def audit(stiffness_N_m, load_N, normals, gaps_m, springs_N_m, displacement_m):
    """Bound each signed penetration for the supplied discrete equations.

    K u + B.T diag(k) positive_part(B u - g) = f.
    Rows of B may include interpolation and either normal direction.
    All generalized displacements have length units. Positive means loaded.
    Returns rational centers and squared radii, without rounded sign tests.
    """
    trial = tuple(map(_number, displacement_m))
    n = len(trial)

    def vector(row):
        values = tuple(map(_number, row))
        if not n or len(values) != n:
            raise ValueError("one value per free displacement required")
        return values

    force = vector(load_N)
    matrix = tuple(map(vector, stiffness_N_m))
    if len(matrix) != n or matrix != tuple(zip(*matrix)):
        raise ValueError("symmetric square stiffness required")
    rows = tuple(map(vector, normals))
    gaps = tuple(map(_number, gaps_m))
    springs = tuple(map(_number, springs_N_m))
    if (not rows or len(rows) != len(gaps) or len(rows) != len(springs)
            or not all(map(any, rows)) or min(springs) <= 0):
        raise ValueError("each nonzero contact row needs a gap and positive spring")

    def penetration(state):
        return tuple(_dot(row, state)-g for row, g in zip(rows, gaps))

    start = penetration(trial)
    pressure = tuple(k*max(0, x) for k, x in zip(springs, start))
    residual = tuple(f-_dot(row, trial)-_dot(col, pressure)
                     for f, row, col in zip(force, matrix, zip(*rows)))
    correction, *influence = _solve(matrix, (residual, *rows))
    norm2 = _dot(residual, correction)
    # For e = exact - trial, monotonicity gives e.K.e <= e.r.
    # Complete the square before projecting onto each normal.
    cells = []
    for row, x, h in zip(rows, start, influence):
        center = x+_dot(row, correction)/2
        radius2 = norm2*_dot(row, h)/4
        if center > 0 and center**2 > radius2:
            state = "loaded"
        elif center <= 0 and center**2 >= radius2:
            state = "unloaded"
        else:
            state = "unresolved"
        cells.append(dict(trial_m=x, center_m=center, radius_m2=radius2, state=state))

    # Independently test the trial branch by solving the constrained
    # linear equations exactly. A rejected branch supplies no solution.
    active = [i for i, x in enumerate(start) if x > 0]
    tangent = [[value+sum(springs[i]*rows[i][j]*rows[i][l] for i in active)
                for l, value in enumerate(row)] for j, row in enumerate(matrix)]
    right = [f+sum(springs[i]*rows[i][j]*gaps[i] for i in active)
             for j, f in enumerate(force)]
    candidate, = _solve(tangent, [right])
    signed = penetration(candidate)
    changed = [i for i, (x, y) in enumerate(zip(start, signed)) if (x > 0) != (y > 0)]
    return dict(residual_N=residual, dual_norm_squared_J=norm2, cells=cells,
                branch_changes=changed, solution_m=None if changed else candidate,
                solution_penetration_m=None if changed else signed)
