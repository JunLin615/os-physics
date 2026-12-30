"""Separate inertia and stiffness quadrature at identical eighth-pulse node positions."""
import json

import numpy as np
from numpy.polynomial.legendre import Legendre
from scipy.linalg import eigh

from .base_probe_arrival_plane import line, readout
from .base_probe_wave_drag import EDGES, INITIAL, POINT, SIZE, TAU, green
from .base_probe_wave_volume import responses


def forms(length, cells, order):
    x, mass, gradient, stiffness = line(length, cells, order)
    h = length/cells
    q = h/order
    points = 2*x[:order+1]/h-1
    high = Legendre.basis(order)(points)
    weights = q/(order+1)/high**2
    # Only the highest Legendre self-product is underintegrated.
    update = (h/(2*order+1)-q)*np.outer(weights*high, weights*high)/q**2
    exact = np.diag(mass)
    for j in range(cells):
        s = slice(j*order, (j+1)*order+1)
        exact[s, s] += update
    return np.diag(mass), exact, gradient, stiffness


def product(matrices):
    return np.kron(np.kron(matrices[0], matrices[1]), matrices[2])


def system(order, inertia, strain):
    """0 is diagonal Lobatto quadrature, 1 is exact element integration."""
    if order not in (1, 2) or inertia not in (0, 1) or strain not in (0, 1):
        raise ValueError("use matched degrees one and two and binary quadrature choices")
    counts = [n//order for n in (12, 2, 2)]
    tables = [forms(length, n, order) for length, n in zip(SIZE, counts, strict=True)]
    scalar = product([a[inertia] for a in tables])
    # Translational inertia includes the prescribed x=0 nodes.
    load = np.kron(np.eye(3), -scalar[9:].sum(axis=1)[:, None])
    m = np.kron(np.eye(3), scalar[9:, 9:])
    weights = [a[strain] for a in tables]
    parts = []
    for i in range(3):
        block = weights.copy()
        block[i] = tables[i][3]
        parts.append(product(block))
    k = np.zeros_like(m)
    for i in range(3):
        for j in range(3):
            if i == j:
                block = sum(parts)+2*parts[i]
            else:
                block = weights.copy()
                block[i], block[j] = tables[i][2], tables[j][2].T
                cross = product(block)
                block = cross+cross.T
            k[i*108:(i+1)*108, j*108:(j+1)*108] = 640*block[9:, 9:]
    tip = np.zeros(108)
    tip[-9:] = np.kron(*[readout(counts[j], order, .1*POINT[j]/SIZE[j]) for j in (1, 2)])
    return k, m, load, np.kron(np.eye(3), tip[None])


def tip_field(order, inertia, strain):
    k, m, load, _ = system(order, inertia, strain)
    square, modes = eigh(k, m)
    if square[0] <= 0:
        raise ArithmeticError("nonpositive eigenvalue")
    modal = -(modes.T @ load)
    local = modes.reshape(3, 12, 9, -1)[:, -1]
    pieces = [np.einsum("dgm,md,jm->gj", responses(np.sqrt(square), tau), modal, local[i],
                        optimize=True) for i, tau in enumerate(TAU)]
    memory = -np.diff(np.exp(-EDGES[:, None]/TAU), axis=0)*INITIAL*TAU/np.diff(EDGES)[:, None]
    return (np.stack(pieces, axis=1)+memory[:, :, None]).reshape(len(memory), 3, 3, 3)


def evaluate(order, inertia, strain):
    tip = tip_field(order, inertia, strain)
    y, z = [readout(2//order, order, .1*POINT[j]/SIZE[j]) for j in (1, 2)]
    return np.einsum("gijk,j,k->gi", tip, y, z)


def study():
    reference = green(48)
    rows = []
    for order in (1, 2):
        errors = np.array([[evaluate(order, i, s)-reference for s in (0, 1)] for i in (0, 1)])
        interaction = errors[1, 1]-errors[1, 0]-errors[0, 1]+errors[0, 0]
        rows.append(dict(order=order, minus_green_m=errors.tolist(),
                         peak_norm_m=np.linalg.norm(errors, axis=-1).max(axis=-1).tolist(),
                         interaction_m=interaction.tolist(),
                         interaction_peak_m=float(np.linalg.norm(interaction, axis=1).max())))
    return dict(indices=["inertia", "strain"], rules=["lobatto", "exact"], rows=rows)


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
