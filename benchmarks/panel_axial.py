"""Propagate a 3D boundary solution into the mirrored elastic cross-slope adjoint."""
import argparse
from functools import lru_cache
import json

import numpy as np

from .panel_bending import divergence, influence
from .panel_section import rule
from .panel_depth import dual_model
from .panel_patch import response
from .panel_transform import invert


def axial(u, x):
    """X(x)/X(1) for unit rear Biot number, allowing large complex modes."""
    reflection = (u-1)/(u+1)
    return (np.exp((x-1)*u)+reflection*np.exp(-(x+1)*u))/(1+reflection*np.exp(-2*u))


def lagrange(q, grid):
    values = np.ones((len(q), len(grid)))
    for i, xi in enumerate(grid):
        for j, xj in enumerate(grid):
            if i != j:
                values[:, i] *= (q-xj)/(xi-xj)
    return values


def tensor_weights(model, degree):
    """Integrate local tensor interpolation against linear virtual divergence."""
    if type(degree) is not int or degree < 1:
        raise ValueError("use positive interpolation degree")
    ids, div, scaled = divergence(model)
    nodes = np.asarray(model["nodes_m"])/.01
    axes = [np.unique(v) for v in nodes.T]
    grid = .5-.5*np.cos(np.pi*np.arange(degree+1)/degree)
    samples = [np.r_[np.concatenate([a+(b-a)*grid[:-1] for a, b in zip(v, v[1:])]), v[-1]]
               for v in axes]
    idx = np.stack([np.searchsorted(v, x[ids]) for v, x in zip(axes, nodes.T)], axis=-1)
    origin = idx.min(axis=1)
    patterns, tags = np.unique(idx-origin[:, None], axis=0, return_inverse=True)
    tags = tags.ravel()
    bary, w = rule((3*degree+5)//2)
    weight = np.zeros(tuple(map(len, samples)))
    offset = np.indices((degree+1,)*3).reshape(3, -1)
    for i, pattern in enumerate(patterns):
        take = tags == i
        x, y, z = (lagrange(q, grid) for q in (bary @ pattern).T)
        shape = np.einsum("qi,qj,qk->qijk", x, y, z).reshape(len(w), -1)
        stencil = (bary.T*w) @ shape
        values = (scaled[take, None]*div[take]) @ stencil
        indices = degree*origin[take].T[:, :, None]+offset[:, None, :]
        np.add.at(weight, tuple(indices), values)
    xyz = np.stack(np.meshgrid(*samples, indexing="ij"), axis=-1)
    return xyz.reshape(-1, 3), weight.ravel()


@lru_cache(maxsize=4)
def structure(n, depth, degree=0):
    model = dual_model(n, depth, axis=2, mirror_depth=True)
    if degree:
        return tensor_weights(model, degree)
    return np.asarray(model["nodes_m"])/.01, influence(model)


def projection(nodes, weights, ny, nz):
    """Group equal x planes before applying the axial factors at each s."""
    def basis(v, count):
        return np.cos(np.pi*np.outer(v, np.arange(count)))*np.r_[1., np.full(count-1, np.sqrt(2.))]
    x, y, z = nodes.T
    Y, Z = basis(y, ny), basis(z, nz)
    planes = np.unique(x)
    moments = []
    for v in planes:
        take = x == v
        moments.append(Y[take].T @ (weights[take, None]*Z[take]))
    moments = np.array(moments)

    def project(u, field):
        return np.sum(moments*axial(u, planes[:, None, None])*field)

    return project


def compare(n, depth, ny, nz, span=(0., .5), order=20, degree=0):
    project = projection(*structure(n, depth, degree), ny, nz)
    step = response(ny, nz, span, projector=project)
    def integral(s):
        return step(s)/s
    heating = invert(integral, .1, order)/.1
    cooling = invert(integral, .2, order)/.1-2*heating
    return dict(n=n, depth=depth, ny=ny, nz=nz, span=span, order=order, degree=degree,
                mean_difference_rad=[heating, cooling])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4])
    p.add_argument("--depth", type=int, nargs="+", default=[2, 4])
    p.add_argument("--thermal", type=int, nargs="+", default=[8, 16])
    p.add_argument("--order", type=int, default=20)
    p.add_argument("--degree", type=int, nargs="+", default=[0, 2])
    a = p.parse_args()
    for n in a.n:
        for d in a.depth:
            for degree in a.degree:
                for t in a.thermal:
                    row = compare(n, d, 4*t, t, order=a.order, degree=degree)
                    print(json.dumps(row, allow_nan=False), flush=True)
