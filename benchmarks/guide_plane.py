"""Independent Q2 plane-strain extension of the zero-Poisson guide coupon."""
import argparse
import json

import numpy as np
from scipy.sparse import bmat, csr_matrix, kron
from scipy.sparse.linalg import splu

from .guide_pixel_feedback import E, F, K, L, W


def line(n, length, points):
    """Nodal interpolation and physical derivative at element Gauss points."""
    r, w = np.polynomial.legendre.leggauss(points)
    h = float(length)/n
    indices = np.repeat(2*np.arange(n), points)[:, None]+np.arange(3)
    rows = np.repeat(np.arange(n*points), 3)

    def assemble(values):
        return csr_matrix((np.tile(np.column_stack(values), (n, 1)).ravel(),
                           (rows, indices.ravel())), shape=(n*points, 2*n+1))

    return (assemble([r*(r-1)/2, 1-r*r, r*(r+1)/2]),
            assemble([(2*r-1)/h, -4*r/h, (2*r+1)/h]), np.tile(w*h/2, n))


def grams(n, length):
    a, d, w = line(n, length, 3)

    def pair(u, v):
        return u.T @ v.multiply(w[:, None])

    return pair(a, a), pair(d, d), pair(a, d)


def end_matrix(n):
    """Condense the interior with ux=0 at x=0 and uy=0 at x=L."""
    mx, dx, bx = grams(2*n, L)
    my, dy, by = grams(n, W)
    xx, yy = kron(dx, my), kron(mx, dy)
    # (ux,y + uy,x)^2 contributes both diagonal and mixed terms.
    xy = kron(bx, by.T)
    full = float(E*W)*bmat([[xx+.5*yy, .5*xy], [.5*xy.T, yy+.5*xx]], format="csr")
    x, y = np.arange(full.shape[0]).reshape(2, 4*n+1, 2*n+1)
    trace = x[-1]
    inside = np.concatenate((x[1:-1].ravel(), y[:-1].ravel()))
    h = full[trace][:, trace].toarray()
    cross = full[inside][:, trace]
    solve = splu(full[inside][:, inside].tocsc())
    return h-cross.T @ solve.solve(cross.toarray())


def response(h, bias, slope, points, *, split=False):
    """Apply the linear traction and integrate both opposed pressure laws."""
    if type(points) is not int or points < 2:
        raise ValueError("at least two points for the applied traction")
    a, _, w = line((len(h)-1)//2, W, points)
    y = a @ np.linspace(0, 1, len(h))
    load = a.T @ (float(F/W)*w*(bias+slope*(2*y-1)))
    gap = float(F*L/(E*W**2))
    spring = float(K*W)*w

    def active(v):
        return (v > gap).astype(int)-(v < -gap)

    signs = active(a @ np.linalg.solve(h, load))
    changes = []
    for _ in range(12):
        tangent = h+(a.T @ a.multiply((spring*abs(signs))[:, None])).toarray()
        u = np.linalg.solve(tangent, load+a.T @ (spring*signs*gap))
        v = a @ u
        new = active(v)
        changes.append(int(np.count_nonzero(new != signs)))
        if not changes[-1]:
            break
        signs = new
    plus = spring*np.maximum(v-gap, 0)
    minus = spring*np.maximum(-v-gap, 0)
    defect = h @ u + a.T @ (plus-minus)-load
    result = dict(bias=bias, slope=slope, points=points, sign_changes=changes,
                  stable=not changes[-1], force_N=[float(plus.sum()), float(minus.sum())],
                  residual_N=float(max(abs(defect))))
    if split:
        from .guide_edge_roots import rebalance
        result["split"] = rebalance(h, load, u, gap, float(K*W**2))
    return result


def study(n, counts, *, split=False):
    if type(n) is not int or n < 1:
        raise ValueError("positive transverse cell count required")
    h = end_matrix(n)
    return dict(n=n, free_coordinates=8*n*(2*n+1),
                cases=[response(h, a, b, p, split=split) for p in counts
                       for a, b in ((1, 0), (1, 1), (0, 16), (0, -16))])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", nargs="+", type=int, default=[2, 4, 8, 16, 32])
    parser.add_argument("--points", nargs="+", type=int, default=[8, 32])
    parser.add_argument("--split", action="store_true")
    args = parser.parse_args()
    print(json.dumps([study(n, args.points, split=args.split) for n in args.cells], allow_nan=False))
