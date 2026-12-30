"""Exact nominal P2 bulk assembly and force perturbation on the wedge coupon."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from math import inf, nextafter

import numpy as np

from benchmarks.replay_gap_coupled import _apply, _rows
from benchmarks.replay_gap_energy import coercivity, _upper_root
from benchmarks.replay_gap_patch import audit


def cross(a, b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i, j in ((1, 2), (2, 0), (0, 1)))


@lru_cache(maxsize=48)
def element(vectors):
    """Three edge vectors from vertex zero. Exact degree-two integration."""
    a, b, c = vectors
    normals = [cross(b, c), cross(c, a), cross(a, b)]
    det = sum(x*y for x, y in zip(a, normals[0]))
    gradients = [[x/det for x in row] for row in normals]
    gradients.insert(0, [-sum(col) for col in zip(*gradients)])
    # Values of each linear gradient at the four vertices.
    fields = [[[((4 if i == j else 0)-1)*x for x in g] for j in range(4)]
              for i, g in enumerate(gradients)]
    for i, j in combinations(range(4), 2):
        fields.append([[4*x for x in gradients[j if k == i else i]] if k in (i, j)
                       else [Q(0)]*3 for k in range(4)])
    # Integral of lambda_i lambda_j is V*(1+delta_ij)/20.
    columns = [[(*col, sum(col)) for col in zip(*field)] for field in fields]
    scale = 70_000_000_000*abs(det)/240  # shear modulus E/2 at nu=0
    rows = [[Q(0)]*30 for _ in range(30)]
    for i, left in enumerate(columns):
        for j, right in enumerate(columns):
            product = [[sum(x*y for x, y in zip(u, v)) for v in right] for u in left]
            trace = sum(product[k][k] for k in range(3))
            for r in range(3):
                for s in range(3):
                    rows[3*i+r][3*j+s] = scale*(product[s][r]+(trace if r == s else 0))
    return rows


def assemble(x, cells, edges, shape):
    # Snap to exact subdivisions of the represented side lengths.
    lengths = tuple(map(Q, (.02, .01, .01)))
    coords = [[round(Q(v)*n/L)*L/n for v, n, L in zip(p, shape, lengths)] for p in x.tolist()]
    if any(a[1:] != list(map(Q, b[1:])) for a, b in zip(coords, x.tolist())):
        raise ValueError("gap coordinates changed")
    mids = {tuple(edge): len(x)+i for i, edge in enumerate(edges)}
    coords.extend([(a+b)/2 for a, b in zip(coords[i], coords[j])] for i, j in edges)
    matrix = [{} for _ in range(3*len(coords))]
    for cell in cells:
        vertices = [coords[i] for i in cell]
        local = element(tuple(tuple(x-y for x, y in zip(p, vertices[0])) for p in vertices[1:]))
        ids = list(cell)+[mids[tuple(sorted(pair))] for pair in combinations(cell, 2)]
        dofs = [3*int(i)+axis for i in ids for axis in range(3)]
        for i, row in zip(dofs, local):
            for j, value in zip(dofs, row):
                matrix[i][j] = matrix[i].get(j, 0)+value
    return coords, matrix


def compare(k, f, t, x, cells, edges, faces, spring, shape):
    coords, exact = assemble(x, cells, edges, shape)
    free = [row[0][0] for row in _rows(t.T)]
    lam = coercivity(k[free][:, free])
    if lam is None:
        return dict(unresolved="stored coercivity")
    mask = set(free)
    strain = Q(2.e-5)*10
    affine = [v for p in coords for v in (p[0]*strain, Q(0), Q(0))]
    if any(v and i not in mask for i, v in enumerate(affine)):
        raise ValueError("incompatible free expansion")
    stored = _rows(k)
    residual = _apply(stored, affine)
    defect = sum((residual[i]-Q(float(f[i])))**2 for i in free)
    columns = [Q(0)]*len(affine)
    maximum = Q(0)
    for i in free:
        row = dict(stored[i])
        total = Q(0)
        for j in (row.keys() | exact[i].keys()) & mask:
            value = abs(row.get(j, 0)-exact[i].get(j, 0))
            columns[j] += value
            total += value
        maximum = max(maximum, total)
    delta = max(maximum, max(columns))
    if delta >= lam:
        return dict(unresolved="nominal coercivity")
    # Uniform detached expansion solves the nominal system exactly.
    # Bound the contact residual there for every coefficient in [-1,1].
    reach = max(Q(3, 5)*affine[3*i] for face in faces for i in face)
    excess = max(Q(0), reach-Q(2.3e-6)+3*Q(5.e-8))
    stiffness = Q(spring)*Q(.01)**2
    # p*(free excess - p/k) <= k*free excess_+**2/4 pointwise.
    movement = Q(_upper_root(stiffness*excess**2/(4*(lam-delta))))
    mismatch = Q(_upper_root(defect))+delta*movement
    return dict(stiffness_error_N_m=nextafter(float(delta), inf),
                detached_residual_N=_upper_root(defect),
                nominal_motion_from_free_m=nextafter(float(movement), inf),
                force_difference_N=_upper_root(stiffness*mismatch**2/(4*lam)))


def study(layers):
    if layers not in (1, 2):
        raise ValueError("choose one or two layers")
    shape = (4, 2, layers)
    result = {}
    def capture(*args):
        result.update(compare(*args, shape))
    audit(0, 0, shape=shape, geometry=capture)
    return result or dict(unresolved="missing coupon")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", type=int, default=1)
    print(json.dumps(study(parser.parse_args().layers), allow_nan=False))
