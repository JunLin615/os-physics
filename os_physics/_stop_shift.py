"""Control equilibrium error due to unilateral stop integration on a fixed mesh."""
import numpy as np
from scipy.sparse import diags

from ._sparse import factor
from ._stops import _samples


def _row(terms, size):
    if not isinstance(terms, list) or not terms:
        raise ValueError("nonempty list of [dof, weight] terms required")
    row = np.zeros(size)
    for term in terms:
        if (not isinstance(term, list) or len(term) != 2 or type(term[0]) is not int
                or not 0 <= term[0] < size or type(term[1]) not in (float, int)
                or not np.isfinite(term[1])):
            raise ValueError("expected [zero-based displacement dof, finite weight]")
        row[term[0]] += term[1]
    return row


def estimate(x, cells, edges, stiffness, load, u, tangent, stops, faces, observations):
    """Use the coercive elastic part and monotonicity of the exact contact force."""
    h = tangent.T @ stiffness @ tangent
    residual = tangent.T @ (stiffness @ u-load)
    bilateral = [g for g in stops if "gap_m" not in g]
    if bilateral:
        b, area, _, patches = _samples(bilateral, x, cells, edges, len(u))
        d = b @ u
        for section, _, k, rest, _ in patches:
            d[section] -= rest
            area[section] *= k
        projection = b @ tangent
        residual += projection.T @ (area*d)
        h += projection.T @ diags(area) @ projection
    if h.shape[0]:
        solve = factor(.5*(h+h.T), "positive definite detached stiffness required for stop shift")

    def dual(v):
        value = v @ solve(v) if len(v) else 0.
        if not 0 <= value < np.inf:
            raise ArithmeticError("invalid elastic dual norm")
        return np.sqrt(value)

    mids = {tuple(pair): i for i, pair in enumerate(edges or (), len(x))}
    allowance = 0.
    for face, normal, values, missed in faces:
        ids = list(face)
        if mids:
            ids.extend(mids[tuple(sorted((a, b)))] for a, b in zip(face, face[1:]+face[:1]))
        rows = np.array([normal @ tangent[3*i:3*i+3] for i in ids])
        if not mids:
            rows = np.vstack((rows, .5*(rows+np.roll(rows, -1, axis=0))))
        residual += values @ rows
        if missed:
            # Quadratic Bernstein rows bound the dual norm at every point.
            vertices = rows[:3]
            controls = 2*rows[3:]-.5*(vertices+np.roll(vertices, -1, axis=0))
            allowance += missed*max(map(dual, np.vstack((vertices, controls))))
    size = dual(residual)
    readings = {}
    for name, terms in observations.items():
        if not isinstance(name, str) or not name:
            raise ValueError("stop observation names must be nonempty strings")
        row = _row(terms, len(u))
        value = row @ u
        radius = dual(tangent.T @ row)*(size+allowance)
        readings[name] = dict(computed_m=float(value), radius_m=float(radius),
                              interval_m=[float(value-radius), float(value+radius)])
    return dict(residual_sqrtJ=float(size), strip_allowance_sqrtJ=float(allowance),
                bound_sqrtJ=float(size+allowance), readings=readings)
