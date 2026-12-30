"""Enclose the initial contact tangent by integrating clipped P2 products."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import splu

from .fixture_front_motion import _positive
from .fixture_initial_ramp import prepare
from .fixture_mass_rk import model
from .fixture_pressure import _children, _controls, tangent
from .fixture_transfer import SIZE


def gram(shapes, fractions):
    """Sum triangle averages of the shape outer product with signed area factors."""
    q, w = np.polynomial.legendre.leggauss(3)
    u, v = np.meshgrid(.5*(q+1), .5*(q+1))
    weights = (.5*u*np.outer(w, w)).ravel()
    b = np.stack([1-u, u*(1-v), u*v], axis=-1).reshape(-1, 3)
    products = (b[:, :, None]*b[:, None, :]).reshape(9, 9)
    n = shapes.shape[-1]
    values = (products @ shapes.reshape(-1, 9, n)).reshape(-1, n)
    return (values.T*(fractions[:, None]*weights).ravel()) @ values


def clip(shapes, vertices):
    """Integrate over the positive side of an affine field on each triangle."""
    order = vertices.argsort(axis=1)
    a, b, c = np.sort(vertices, axis=1).T
    full = (b > 0) | ((a >= 0) & (c > 0))
    result = gram(shapes[full], np.ones(full.sum()))
    mixed = (a < 0) & (c > 0)
    # One positive corner adds a triangle. Two subtract a negative corner.
    rows = np.where((b > 0)[:, None], order, order[:, ::-1])[mixed]
    unit = np.eye(3)[rows]
    values = np.take_along_axis(vertices[mixed], rows, axis=1)
    ratios = values[:, :1]/(values[:, :1]-values[:, 1:])
    cut = unit.copy()
    cut[:, 1:] = unit[:, :1]+ratios[:, :, None]*(unit[:, 1:]-unit[:, :1])
    mapped = cut[:, None] @ shapes[mixed].transpose(0, 3, 1, 2) @ cut[:, None].transpose(0, 1, 3, 2)
    signed = np.where(b[mixed] > 0, -1., 1.)*ratios.prod(axis=1)
    return result+gram(mapped.transpose(0, 2, 3, 1), signed)


def enclosure(grid_m, depth):
    """Lower and upper matrices (N/m), and pressure missed by the lower cut (N)."""
    grid = np.asarray(grid_m, float)
    p = (len(grid)-1)//2 if grid.ndim == 2 else 0
    if (not p or grid.shape != (2*p+1, 4*p+1) or not np.isfinite(grid).all()
            or type(depth) is not int or depth < 0):
        raise ValueError("finite shoe grid and nonnegative depth required")
    shapes = np.stack([_controls(row.reshape(grid.shape)) for row in np.eye(grid.size)], axis=-1)
    scale = 1.e12*SIZE[0]*SIZE[1]/(10*len(shapes))
    resolved = np.zeros((grid.size, grid.size))
    children = _children()
    for level in range(depth+1):
        blocks = shapes @ grid.ravel()
        full = (blocks.min(axis=(1, 2)) >= 0.) & (blocks.max(axis=(1, 2)) > 0.)
        resolved += scale*gram(shapes[full], np.ones(full.sum()))
        mixed = ~full & (blocks.max(axis=(1, 2)) > 0.)
        shapes = shapes[mixed]
        if not len(shapes):
            return resolved, resolved, 0.
        if level == depth:
            v = blocks[mixed].diagonal(axis1=1, axis2=2)
            defect = blocks[mixed]-.5*(v[:, :, None]+v[:, None, :])
            guard = (2/3)*abs(defect).max(axis=(1, 2))[:, None]
            lower, upper = v-guard, v+guard
            # On the unresolved strip the true positive part is at most 2*guard.
            missed = scale*(2*guard[:, 0] @ (_positive(upper)-_positive(lower)))
            return resolved+scale*clip(shapes, lower), resolved+scale*clip(shapes, upper), missed
        sub = children[:, None] @ shapes.transpose(0, 3, 1, 2)[:, None] @ children[:, None].transpose(0, 1, 3, 2)
        shapes = sub.reshape(-1, grid.size, 3, 3).transpose(0, 2, 3, 1)
        scale *= .25


def audit(grid, jac, trace_gram, gain, depth):
    return compare_cut(grid, jac, trace_gram, gain, depth, enclosure(grid, depth))


def force_interval(grid, jac, root, gain, bounds):
    """Force discrepancy in the dual norm specified by root and gain."""
    lower, _, missed = bounds
    pressure = np.linalg.norm(root.T @ ((lower-jac) @ grid.ravel()))
    return max(0., pressure-gain*missed), pressure+gain*missed


def compare_cut(grid, jac, trace_gram, gain, depth, bounds):
    lower, upper, missed = bounds
    root = np.linalg.cholesky(trace_gram)
    errors = [root.T @ (matrix-jac) @ root for matrix in (lower, upper)]
    low, high = map(np.linalg.eigvalsh, errors)
    lo, hi = low[0], high[-1]
    minimum, maximum = force_interval(grid, jac, root, gain, bounds)
    return dict(depth=depth, eigen_interval_per_s2=[lo, hi],
                norm_min_per_s2=max(0., low[-1], -high[0]),
                force_min_sqrtkg_m_s2=minimum,
                active_m2=[lower.sum()*1.e-12, upper.sum()*1.e-12],
                missed_N=missed, force_error_sqrtkg_m_s2=maximum)


def check(depths=(4, 6, 8), orders=(12,)):
    from .fixture_mass_tube import controls

    run = prepare()
    if "unresolved" in run:
        return run
    op = {}
    try:
        model(run, operators=op)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc), stage="initial")
    trace, grid = op["trace"], op["penetration_m"]
    trace_gram = trace @ splu(op["mass"].tocsc()).solve(trace.T.toarray())
    basis = controls(grid.shape)
    gain = np.sqrt(np.max(np.sum((basis @ trace_gram)*basis, axis=1)))
    cases = []
    for order in orders:
        jac = tangent(grid, order)[1].toarray()
        cases.extend(dict(order=order, **audit(grid, jac, trace_gram, gain, d)) for d in depths)
    return dict(reference_order=run["cut_order"], cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--depths", type=int, nargs="+", default=(4, 6, 8))
    p.add_argument("--orders", type=int, nargs="+", default=(12,))
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
