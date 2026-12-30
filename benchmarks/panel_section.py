"""Integrate full Q2 temperature against P2 elastic divergence, without resampling."""
import argparse
import json

import numpy as np

from .panel_bending import divergence
from .panel_depth import dual_model, temperatures


def rule(count=4):
    """Normalized tetrahedral Duffy rule exact through degree 2*count-3."""
    x, w = np.polynomial.legendre.leggauss(count)
    a, b, c = (s.ravel() for s in np.meshgrid(*[(1+x)/2]*3, indexing="ij"))
    weight = np.einsum("i,j,k->ijk", w, w, w).ravel()*6/8*(1-a)**2*(1-b)
    return np.column_stack((a, (1-a)*b, (1-a)*(1-b)*c, (1-a)*(1-b)*(1-c))), weight


def basis(u):
    return np.column_stack(((1-u)*(1-2*u), 4*u*(1-u), u*(2*u-1)))


def weights(n, depth):
    # Every tetrahedron is inside one thermal element. Infer the local
    # coordinate at each corner using the registered brick indices.
    model = dual_model(n, depth)
    ids, div, scaled = divergence(model)
    i, _, j = np.unravel_index(ids, (n+1, depth+1, n+1), order="F")
    j = n-j
    ix, iy = i.min(axis=1), j.min(axis=1)
    code = np.column_stack((i-ix[:, None], j-iy[:, None]))
    bary, w = rule()
    samples = np.zeros((n+1, n+1))
    full = np.zeros((2*n+1, 2*n+1))
    for pattern in np.unique(code, axis=0):
        mask = np.all(code == pattern, axis=1)
        bx, by = basis(bary @ pattern[:4]), basis(bary @ pattern[4:])
        # Each stencil maps four corner divergences to nine Q2 weights.
        stencil = np.einsum("q,qi,qj,qk->ijk", w, bary, bx, by)
        coeff = scaled[mask, None]*div[mask]
        value = np.einsum("ni,ijk->njk", coeff, stencil)
        np.add.at(full, (2*ix[mask, None, None]+np.arange(3)[:, None],
                         2*iy[mask, None, None]+np.arange(3)), value)
        np.add.at(samples, (i[mask], j[mask]), (coeff+coeff.sum(axis=1, keepdims=True))/20)
    return samples, full


def compare(n, depth):
    vertex, full = weights(n, depth)
    rows = []
    for shield in (False, True):
        d = temperatures(n, n, shield)
        sampled = np.einsum("ij,ijk->k", vertex, d[::2, ::2])
        integrated = np.einsum("ij,ijk->k", full, d)
        rows.append(dict(shield=shield, sampled_rad=sampled.tolist(), integrated_rad=integrated.tolist(),
                         sampling_error_rad=(sampled-integrated).tolist()))
    return dict(n=n, depth=depth, rows=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4, 8])
    p.add_argument("--depth", type=int, nargs="+", default=[1, 2, 4])
    a = p.parse_args()
    for n in a.n:
        for z in a.depth:
            print(json.dumps(compare(n, z), allow_nan=False), flush=True)
