"""P2 heat residuals for piecewise linear material data."""
from itertools import combinations

import numpy as np

from . import _conductivity, _sparse
from ._stiffness_law import volume_rule


def _check(t, low, high):
    """Use the Bernstein hull first, then stationary values on each subsimplex."""
    i, j = np.triu_indices(4, 1)
    coeff = 2*t[:, 4:] - .5*(t[:, i]+t[:, j])
    bad = (t.min(axis=1) < low) | (t.max(axis=1) > high)
    for n in np.flatnonzero(~bad & ((coeff.min(axis=1) < low) | (coeff.max(axis=1) > high))):
        matrix = np.diag(t[n, :4])
        matrix[i, j] = matrix[j, i] = coeff[n]
        # T = lambda.T @ matrix @ lambda. A singular stationary set
        # reaches the boundary with the same value.
        for size in (2, 3, 4):
            for face in combinations(range(4), size):
                sub = matrix[np.ix_(face, face)]
                diff = sub[1:] - sub[0]
                try:
                    b = np.linalg.solve(diff[:, 1:]-diff[:, :1], -diff[:, 0])
                except np.linalg.LinAlgError:
                    continue
                weights = np.r_[1-b.sum(), b]
                if min(weights) > 0 and not low <= weights @ sub @ weights <= high:
                    bad[n] = True
    return np.flatnonzero(bad)


def _parse(table, storage, baseline):
    key = "capacity_J_m3K" if storage else "conductivity_W_mK"
    if not isinstance(table, dict) or set(table) != {"temperature_K", key}:
        raise ValueError(f"each table needs temperature_K and {key}")
    t = np.asarray(table["temperature_K"], float)
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all()
            or t[0] <= 0 or np.any(np.diff(t) <= 0)):
        raise ValueError("table needs increasing positive temperature_K")
    if storage:
        c = np.asarray(table[key], float)
        if c.shape != t.shape or not np.isfinite(c).all() or min(c) <= 0:
            raise ValueError("table needs positive capacity_J_m3K at each knot")
        values = c-baseline
    else:
        k = _conductivity.field(table[key], len(t))
        _conductivity.positive(k)
        if k.ndim == 1:
            k = k[:, None, None]*np.eye(3)
        values = k - (baseline if baseline.ndim else baseline*np.eye(3))
    # Extend by constants for Newton trials only. Each accepted field is checked.
    slope = np.zeros((len(t)+1,)+values.shape[1:])
    slope[1:-1] = np.diff(values, axis=0)/np.diff(t).reshape((-1,)+(1,)*(values.ndim-1))
    area = None
    if storage:
        area = np.r_[0., np.cumsum(.5*(values[1:]+values[:-1])*np.diff(t))]

    def evaluate(temp):
        segment = np.searchsorted(t, temp, side="right")
        anchor = np.maximum(segment-1, 0)
        change = temp-t[anchor]
        derivative = slope[segment]
        if storage:
            increment = derivative*change
            return area[anchor]+change*(values[anchor]+.5*increment), values[anchor]+increment
        return values[anchor]+derivative*change[..., None, None], derivative

    return t[0], t[-1], evaluate


def build(nodes, dofs, ids, baseline, reference, *, tables, quadrature_order=4, storage=False):
    if type(quadrature_order) is not int or quadrature_order < 4:
        raise ValueError("table quadrature_order must be an integer >= 4")
    if not isinstance(tables, (list, tuple)) or len(tables) != len(baseline):
        raise ValueError("give one table per material")
    groups = [(np.flatnonzero(np.asarray(ids) == i), *_parse(table, storage, baseline[i]))
              for i, table in enumerate(tables)]
    xyz = np.asarray(nodes, float)[dofs[:, :4]]
    jac = xyz[:, 1:]-xyz[:, :1]
    volume = np.linalg.det(jac)/6
    rule = volume_rule(quadrature_order)
    w = np.array([p for p, _ in rule])
    weights = np.array([v for _, v in rule])
    i, j = np.triu_indices(4, 1)
    shape = np.column_stack((w*(2*w-1), 4*w[:, i]*w[:, j]))
    if not storage:
        inv = np.linalg.inv(jac).transpose(0, 2, 1)
        grad = np.concatenate((-inv.sum(axis=1, keepdims=True), inv), axis=1)
        eye = np.eye(4)
        deriv = np.concatenate(((4*w-1)[:, :, None]*eye,
                                4*(w[:, i, None]*eye[j]+w[:, j, None]*eye[i])), axis=1)

    def check(temp):
        for cells, low, high, _ in groups:
            bad = _check(temp[dofs[cells]], low, high)
            if len(bad):
                raise ValueError(f"tetrahedron {cells[bad[0]]} outside table [{low}, {high}] K")

    def correction_at(d, old=None, dt=None):
        local = np.empty(dofs.shape)
        blocks = np.empty((*dofs.shape, 10))
        batch = max(1, 16384//len(rule))
        for cells, _, _, evaluate in groups:
            for start in range(0, len(cells), batch):
                rows = cells[start:start+batch]
                ids = dofs[rows]
                values = d[ids]
                field, slope = evaluate(reference+values @ shape.T)
                dv = volume[rows, None]*weights
                if storage:
                    initial, _ = evaluate(reference+old[ids] @ shape.T)
                    local[rows] = ((field-initial)*dv/dt) @ shape
                    blocks[rows] = shape.T @ ((slope*dv/dt)[..., None]*shape)
                else:
                    B = deriv @ grad[rows, None]
                    grad_t = np.einsum("eqij,ei->eqj", B, values)
                    weighted = B*dv[..., None, None]
                    flux = weighted @ field
                    local[rows] = np.einsum("eqij,eqj->ei", flux, grad_t)
                    extra = np.einsum("eqij,eqj->eqi", weighted @ slope, grad_t)
                    blocks[rows] = (np.einsum("eqik,eqjk->eij", flux, B)
                                    + extra.transpose(0, 2, 1) @ shape)
        rate = np.bincount(dofs.ravel(), local.ravel(), minlength=len(d))
        return rate, _sparse.matrix(dofs, blocks, len(d))

    return correction_at, check
