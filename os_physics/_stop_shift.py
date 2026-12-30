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
    # A full face needs only degree-four quadrature, even for a moving P2 cut.
    groups = [{key: stop[key] for key in ("faces", "normal", "gap_m", "stiffness_N_m3")}
              for stop in stops if "gap_m" in stop]
    b, area, _, patches = _samples(groups, x, cells, edges, len(u))
    for section, _, k, _, _ in patches:
        area[section] *= k
    z = b @ tangent
    if h.shape[0]:
        closed = h+z.T @ diags(area) @ z
        invert = factor(.5*(closed+closed.T), "ill-conditioned fully closed stiffness")
    else:
        solve = invert = lambda v: v.copy()

    def compliance(v):
        detached = solve(v)
        seated = invert(v)
        difference = detached-seated
        # Evaluate v'*(H^-1 - (H+F)^-1)*v without subtracting two large energies.
        norm2 = difference @ (h @ difference)+area @ ((z @ seated)**2)
        if not 0 <= norm2 < np.inf:
            raise ArithmeticError("invalid compliance difference")
        return .5*(detached+seated), np.sqrt(norm2)

    correction, spread = compliance(residual)
    readings = {}
    for name, terms in observations.items():
        if not isinstance(name, str) or not name:
            raise ValueError("stop observation names must be nonempty strings")
        row = _row(terms, len(u))
        value = row @ u
        g = tangent.T @ row
        gain = dual(g)
        radius = gain*(size+allowance)
        center = value-g @ correction
        half = .5*spread*compliance(g)[1]+gain*allowance
        readings[name] = dict(computed_m=float(value), radius_m=float(radius),
                              interval_m=[float(value-radius), float(value+radius)],
                              secant_m=[float(center-half), float(center+half)])
    return dict(residual_sqrtJ=float(size), strip_allowance_sqrtJ=float(allowance),
                bound_sqrtJ=float(size+allowance), readings=readings)
