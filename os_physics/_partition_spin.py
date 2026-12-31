"""Rigid base placement with small displacement in material axes."""
import numpy as np

from .overlap import _array


def matrix(table,name):
    R = _array(table.get(name,np.eye(3)),(3,3),"rotation")
    if np.linalg.det(R)<0 or np.max(abs(R.T @ R-np.eye(3)))>1e-12:
        raise ValueError("use a proper orthogonal rotation")
    return R


def frames(mesh,table):
    labels = mesh["cell_bodies"]
    if set(table)-set(labels):
        raise ValueError("unknown rotated body")
    cells = np.asarray(mesh["tetrahedra"])
    result = np.zeros((len(mesh["nodes_m"]),3,3))
    rotations = {name:matrix(table,name) for name in set(labels)}
    blocks = np.array([rotations[name] for name in labels])[:,None]
    result[cells] = blocks
    if np.any(result[cells]!=blocks):
        raise ValueError("inconsistent rotation of bonded nodes")
    return result


def world(R,x):
    return np.einsum("nij,nj->ni",R,x)


def local(R,x):
    return np.einsum("nji,nj->ni",R,x)
