"""Cross independent thermal and elastic refinements at fixed sampling axes."""
import argparse
from functools import lru_cache
import json

import numpy as np
from scipy.linalg import eigh
from scipy.special import exprel

from os_physics import mesh
from .panel_bead_tensor import system, contact
from .panel_bending import influence, virtual_load


def means(M, K, q):
    """Mean rises over equal on/off windows, starting at bath temperature."""
    r, v = eigh(K, M)
    step = (q @ v)/r
    avg = exprel(-.1*r)
    return v @ np.column_stack((step*(1-avg), step*(-np.expm1(-.1*r))*avg))


@lru_cache(maxsize=4)
def temperatures(nx, ny, shield):
    # Use the full background bath as the bare control in both comparisons.
    M, K, q = system(nx, ny, 10000., 0., shield)
    bare = K[:-1, :-1].copy()
    face = slice(-2*ny-1, None)
    bare[face, face] -= (.9 if shield else 1.)*contact(ny)[:-1, :-1]
    delta = means(M, K, q)[:-1]-means(M[:-1, :-1], bare, q[:-1])
    return np.pad(delta.reshape(2*nx, 2*ny+1, 2), ((1, 0), (0, 0), (0, 0)))


def dual_model(n, depth, *, axis=1, mirror_depth=False):
    # Same quarter-turn and mirror convention as the MSH reconstruction.
    grid = mesh.solve([n, depth, n], [.01]*3, "pad", mirror_axes="zy" if mirror_depth else "z",
                      axis_fractions=dict(x=1-np.linspace(1., 0., n+1)**2))
    nodes = np.asarray(grid["nodes_m"])[:, [0, 2, 1]]
    nodes[:, 1] = .01-nodes[:, 1]
    model = dict(nodes_m=nodes.tolist(), tetrahedra=grid["tetrahedra"], order=2,
                 frame="bench", materials=[dict(E_Pa=7e10, nu=.22, alpha_per_K=8e-6)],
                 material_ids=[0]*len(grid["tetrahedra"]),
                 fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)])
    source = dict(integrated_surface=dict(faces=grid["faces"]["x+"]))
    return virtual_load(dict(structure=model, additional_sources=dict(joint=source)), axis=axis)


@lru_cache(maxsize=12)
def mechanical(n, depth):
    dual = dual_model(n, depth)
    # Collapse only after the full 3D adjoint solve. Reverse local z for bench y.
    weight = influence(dual).reshape(n+1, depth+1, n+1, order="F")
    return weight.sum(axis=1)[:, ::-1]


def compare(n, depth, nx, ny, shield):
    if any(type(i) is not int or i < 1 for i in (n, depth, nx, ny)) or nx % n or ny % n:
        raise ValueError("use positive dimensions and thermal counts divisible by mechanical n")
    delta = temperatures(nx, ny, shield)[::2*(nx//n), ::2*(ny//n)]
    shift = np.einsum("ij,ijk->k", mechanical(n, depth), delta)
    return dict(n=n, depth=depth, nx=nx, ny=ny, shield=shield, change_rad=shift.tolist(),
                max_sample_K=float(abs(delta).max()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4, 8])
    p.add_argument("--depth", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--thermal", type=int, nargs="+", default=[8, 16])
    args = p.parse_args()
    for t in args.thermal:
        for shield in (False, True):
            for n in args.n:
                for z in args.depth:
                    print(json.dumps(compare(n, z, t, 2*t, shield), allow_nan=False), flush=True)
