"""Check the polynomial space, then recompute the patch work with tensor Gauss."""
import argparse
from collections import defaultdict
from itertools import product
import json
from math import prod

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

from .base_probe_airy import airy, gradient, mixed
from .base_probe_fan import fan


def fields(order):
    """Verify static admissibility in rational arithmetic for each generator."""
    for make, (a, b), index in product((airy, mixed), ((0, 1), (0, 2), (1, 2)),
                                       product(range(order), repeat=3)):
        field = make(a, b, index)
        divergence, traction = defaultdict(int), defaultdict(int)
        for (i, j, k), value in field.items():
            if field[j, i, k] != value or sum(k) > 3*order+3 or max(k) > order+3:
                raise ArithmeticError("asymmetric stress or missing polynomial moments")
            for key, term in gradient({k: value}, j):
                divergence[i, key] += term
            for side in ((1,) if j == 0 else (-1, 1)):
                traction[i, j, side, k[:j]+k[j+1:]] += value*side**k[j]
        if any(divergence.values()) or any(traction.values()):
            raise ArithmeticError("generator changes equilibrium")
        yield field


def prism_means(order, degree, indices, rays, weights):
    """Compute tensor averages against the selected Legendre products."""
    nodes, w = leggauss((3*order+3)//2+1)
    t, y, z = np.meshgrid(nodes, nodes, nodes, indexing="ij")
    volume = np.einsum("i,j,k->ijk", w, w, w)/8
    result = np.zeros((3, 3, len(indices)))
    for (a, b), weight in zip(rays, weights, strict=True):
        a, b = float(a), float(b)
        xyz = (-t, .6+.2*y-2*a*(1+t), .2+.2*z-2*b*(1+t))
        tables = [legvander(x.ravel(), degree) for x in xyz]
        cube = np.einsum("i,ij,ik,il->jkl", volume.ravel(), *tables, optimize=True)
        tensor = np.outer([1, a, b], [1, a, b])
        result += 100*float(weight)*tensor[:, :, None]*np.array([cube[k] for k in indices])
    return result


def study(order=2, count=4):
    if type(order) is not int or order < 1:
        raise ValueError("positive projection order required")
    basis = list(fields(order))
    indices = sorted({k for field in basis for _, _, k in field})
    lookup = {k: i for i, k in enumerate(indices)}
    data = np.zeros((len(basis), 3, 3, len(indices)))
    for row, field in enumerate(basis):
        for (i, j, k), coefficient in field.items():
            data[row, i, j, lookup[k]] = float(coefficient)
    # Work uses 5 times the tensor product minus the product of traces.
    norms = np.array([1/prod(2*i+1 for i in k) for k in indices])
    trace = data.trace(axis1=1, axis2=2)
    matrix = data.reshape(len(basis), -1)
    weighted = (data*norms).reshape(matrix.shape)
    gram = 5*weighted@matrix.T-(trace*norms)@trace.T
    scale = np.sqrt(gram.diagonal())
    normalized = gram/scale[:, None]/scale[None, :]
    estimates = {}
    for axis in "yz":
        initial, rays, weights = fan(count, component=axis)
        mean = prism_means(order, order+3, indices, rays, weights)
        rhs = (5*matrix@mean.ravel()-trace@mean.trace())/scale
        solution, _, rank, _ = np.linalg.lstsq(normalized, rhs, rcond=1e-12)
        estimates[axis] = float(initial)-solution@rhs/(500*5*960000)
    return dict(order=order, count=count, generators=len(basis), numerical_rank=int(rank),
                points_per_axis=(3*order+3)//2+1, estimated_m_N=estimates)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=2)
    parser.add_argument("--count", type=int, default=4)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
