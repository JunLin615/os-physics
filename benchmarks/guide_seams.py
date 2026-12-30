"""Couple panel corrections through common Legendre traces and Airy stresses."""
from fractions import Fraction as Q

import numpy as np

from .guide_airy import face_pair, operators, strains, stress
from .guide_panels import designs, kinematic, static


def shared_fields(p, first, second, airy):
    """Global displacement and Airy corrections before restricting to panels."""
    a = operators(p)[1][:p+1, :p]
    right = a.copy()
    right[0, 0] -= 1
    trial = np.full((p+1, p+1, 2), Q())
    trial[:, :first.shape[1], 0] = a @ first
    trial[:, :second.shape[1], 1] = right @ second
    bubbles = np.full((p-1, p-1), Q())
    bubbles[:, :airy.shape[1]] = airy
    return strains(trial), stress(p, [Q()]*(p+1), bubbles)


def shared_designs(p, panels):
    """Floating designs in global coordinates, no boundary penalty."""
    n = p+1
    eye = np.eye(n)
    d, a = operators(p)
    ax = np.asarray(a[:n, :p], float)
    right = ax.copy()
    right[0, 0] -= 1
    y = eye[:, :panels+1]
    dy = np.asarray(d[:n, :panels+1], float)
    dx = np.kron(eye[:, :p], y)
    zero = np.zeros_like(dx)
    primal = np.block([[dx, zero], [zero, 2*np.kron(right, dy)],
                       [np.sqrt(2)*np.kron(ax, dy), dx/np.sqrt(2)]])
    trace = np.column_stack((np.kron(ax.sum(axis=0), y), np.zeros((n, dx.shape[1]))))
    dual, change, _ = designs(p, Q(1))[1]
    indices = np.arange((p-1)**2).reshape(p-1, p-1)[:, :2*(panels-1)].ravel()
    return (primal, trace), (dual[:, indices], change[:, indices])


def restrict_design(global_design, transform):
    matrix, change = global_design
    n = len(change)
    size = int(np.sqrt(matrix.shape[0]//3))
    r = np.asarray(transform, float)
    values = matrix.reshape(3*size, size, -1)
    return (r[:size, :size] @ values).reshape(matrix.shape), r[:n, :n] @ change


def solve_system(rows, p, dual, ratios=None):
    """Assemble a common block and one private block per panel."""
    shared = shared_designs(p, len(rows))[int(dual)]
    common = shared[0].shape[1]
    local = rows[0][0][int(dual)][0].shape[1]
    size = common+local*len(rows)
    gram = np.zeros((size, size))
    force = np.zeros(size)
    boundaries = []
    for i, (system, transform, width, strain, end, stress0, bias, slope) in enumerate(rows):
        matrix, change, weight = system[int(dual)]
        extra, trace = restrict_design(shared, transform)
        design = weight[:, None]*np.column_stack((extra, matrix))
        indices = np.r_[:common, common+i*local:common+(i+1)*local]
        v, g = system[2:]
        load = float(bias)+float(slope)*v[:, 1]
        u = v @ np.asarray(end, float)
        field = [np.asarray(e, float) for e in strain]
        start = u
        if dual:
            field = [np.asarray(t, float)-np.pad(e, ((0, 2), (0, 2)))
                     for t, e in zip(stress0, field, strict=True)]
            field[0][0] = 0.
            start = load-v @ np.asarray(stress0[0][1:, :p+1].sum(axis=0), float)
        residual = np.concatenate((field[0].ravel(), field[1].ravel(), np.sqrt(2)*field[2].ravel()))
        gram[np.ix_(indices, indices)] += float(width)*(design.T @ design)
        force[indices] -= float(width)*(design.T @ (weight*residual))
        boundary = np.zeros((len(g), size))
        boundary[:, indices] = v @ np.column_stack((trace, change))
        boundaries.append((boundary, float(width)*g, start, u if dual else load))
    plus, minus = np.concatenate([
        np.tile(np.asarray(face_pair(ratios[i] if ratios else 1), float)[:, None],
                (1, len(entry[1]))) for i, entry in enumerate(boundaries)], axis=1)
    B, weights, start, target = map(np.concatenate, zip(*boundaries))
    trial = start
    for _ in range(8):
        sign = np.where(abs(trial) > 1, np.sign(trial), 0.)
        k = np.where(sign < 0, minus, plus)
        curvature = 1-abs(sign)*k/(1+k) if dual else abs(sign)*k
        rhs = target-sign*k/(1+k) if dual else target+sign*k
        lhs = gram+B.T @ ((weights*curvature)[:, None]*B)
        coeff = np.linalg.solve(lhs, force+B.T @ (weights*(rhs-curvature*start)))
        trial = start+B @ coeff
        if np.array_equal(sign, np.where(abs(trial) > 1, np.sign(trial), 0.)):
            break
    exact = np.vectorize(Q, otypes=[object])(coeff)
    return exact[:common], exact[common:].reshape(len(rows), local)


def coupled(rows, p, ratios=None):
    """The same rational coefficients are restricted to both sides of each cut."""
    count = len(rows)
    if count < 2 or p < 2*count-1:
        raise ValueError("shared seams need at least two panels and order >= 2*panels-1")
    uv, local = solve_system(rows, p, False, ratios)
    airy, bubbles = solve_system(rows, p, True, ratios)
    (strain, end), dual = shared_fields(p, *uv.reshape(2, p, count+1), airy.reshape(p-1, -1))
    for i, (_, transform, width, *_) in enumerate(rows):
        r = transform[:p+1, :p+1]
        de, du = kinematic(p, width, *local[i].reshape(2, p, p-1))
        dt = static(p, width, bubbles[i].reshape(p-1, p-1))
        yield (([a @ r.T+b for a, b in zip(strain, de)], r @ end+du),
               [a @ transform.T+b for a, b in zip(dual, dt)])
