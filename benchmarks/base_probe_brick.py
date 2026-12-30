"""Check fixed-patch Q2 assembly against rational element integrals."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np
from scipy import sparse

from .base_probe_sparse_patch import assemble


# Q2 basis on [0,1] in ascending monomial order.
basis = ((1, -3, 2), (0, 4, -4), (0, -1, 2))


def integral(a, b, left=Q(0), right=Q(1)):
    return sum(x*y*(right**(i+j+1)-left**(i+j+1))/(i+j+1)
               for i, x in enumerate(a) for j, y in enumerate(b))


def patch(n, lo, hi):
    # Bounds in centimetres, expressed in element coordinates.
    a, b = Q(lo*n, 10), Q(hi*n, 10)
    values = np.full(2*n+1, Q(0), dtype=object)
    for i in range(n):
        l, r = max(a-i, Q(0)), min(b-i, Q(1))
        if l < r:
            for j, p in enumerate(basis):
                values[2*i+j] += integral(p, (1,), l, r)/(b-a)
    return values


def local():
    # All 1-D products are integral after scaling by 30.
    gradients = [(b, 2*c) for _, b, c in basis]
    def line(dx, dy):
        rows = gradients if dx else basis
        cols = gradients if dy else basis
        values = [[30*integral(a, b) for b in cols] for a in rows]
        if any(v.denominator != 1 for row in values for v in row):
            raise ArithmeticError("nonintegral stencil")
        return np.array(values, dtype=np.int64)

    def gram(i, j):
        a, b, c = [line(d == i, d == j) for d in range(3)]
        return np.kron(a, np.kron(b, c))

    M = gram(None, None)
    laplace = sum(gram(i, i) for i in range(3))
    K = np.block([[gram(i, j)+gram(j, i)+(laplace if i == j else 0)
                   for j in range(3)] for i in range(3)])
    return np.kron(np.eye(3, dtype=np.int64), M), K


def bricks(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive mesh count required")
    dofs = np.arange(3*(4*n+1)*(2*n+1)**2).reshape(3, 4*n+1, 2*n+1, 2*n+1)
    cells = np.array([dofs[:, i:i+3, j:j+3, k:k+3].ravel()
                      for i in range(0, 4*n, 2) for j in range(0, 2*n, 2)
                      for k in range(0, 2*n, 2)])
    free = dofs[:, 1:].ravel()

    def scatter(stencil):
        a, b = np.nonzero(stencil)
        data = np.tile(stencil[a, b], len(cells))
        return sparse.csr_matrix((data, (cells[:, a].ravel(), cells[:, b].ravel())),
                                 shape=(dofs.size, dofs.size))[free]

    mass, stiffness = map(scatter, local())
    # Keep the clamp columns for the imposed rigid acceleration.
    load = mass @ np.repeat(np.eye(3, dtype=np.int64), dofs.size//3, axis=0)
    read = np.full(dofs.shape, Q(0), dtype=object)
    read[2, -1] = np.outer(patch(n, 7, 9), patch(n, 5, 7))
    h = Q(1, 10*n)
    return ((mass[:, free], 1200*h**3/30**3), (stiffness[:, free], 480000*h/30**3),
            (load, 1200*h**3/30**3), (read[:, 1:].ravel(), Q(1)))


def compare(actual, reference, scale):
    """Subtract exact binary64 entries from rational values, including zeros."""
    stored = sparse.issparse(actual)
    if stored:
        # Union of the two patterns, including entries that cancel exactly.
        i, j = (abs(actual)+abs(reference)).nonzero()
        actual, reference = (np.asarray(a[i, j]).ravel() for a in (actual, reference))
    pairs = list(zip(actual.ravel().tolist(), reference.ravel().tolist(), strict=True))
    errors = {(x, y): abs(Q(x)-scale*y) for x, y in set(pairs)}
    worst = max(errors.values(), default=Q(0))
    result = dict(max_abs=float(worst), exact_fraction=str(worst))
    if stored:
        sums = np.bincount(i, weights=[float(errors[pair]) for pair in pairs])
        result["row_norm"] = float(sums.max(initial=0.))
    return result


def audit(n):
    result = dict(n=n)
    for key, actual, (reference, scale) in zip(
            ("mass_kg", "stiffness_N_m", "load_kg", "readout"),
            assemble(n), bricks(n), strict=True):
        result[key] = compare(actual, reference, scale)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", nargs="+", type=int, default=[1, 2, 3, 4])
    for n in p.parse_args().n:
        print(json.dumps(audit(n), allow_nan=False))
