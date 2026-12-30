"""Audit low Q2 modes against the long-double tensor action."""
import argparse
import json

import numpy as np
from scipy.sparse.linalg import eigsh

from .base_factor import Elastic, real
from .base_hex import assemble
from .base_matrix import _inverse


def quarter_turn(action, v):
    """Rotate vector components and their positions about the support axis."""
    field = v.reshape(action.shape)
    turned = field.swapaxes(2, 3)[:, :, ::-1, :]
    return np.stack([turned[0], -turned[2], turned[1]]).ravel()


def rotation_error(action, modes):
    """Largest relative M-distance of rotated columns to the supplied span."""
    mv = np.column_stack([action.mass(col) for col in modes.T])
    inverse = _inverse(modes.T @ mv)
    errors = []
    for col in modes.T:
        y = quarter_turn(action, col)
        e = y-modes @ (inverse @ (mv.T @ y))
        errors.append(np.sqrt((e @ action.mass(e))/(y @ action.mass(y))))
    return float(max(errors))


def study(divisions=3, count=12):
    if np.finfo(real).nmant <= 52:
        raise RuntimeError("extended precision required")
    action = Elastic(divisions)
    if type(count) is not int or not 0 < count < np.prod(action.shape):
        raise ValueError("need positive mode count below number of free DOFs")
    m, k, _, _, _, order = assemble(divisions, return_permutation=True)
    square, v = eigsh(k, M=m, k=count, sigma=0., which="LM",
                      v0=np.random.default_rng(94).normal(size=m.shape[0]))
    if not np.all(square > 0):
        raise ArithmeticError("nonpositive squared frequency")
    modes = v[order].astype(real)
    av = np.column_stack([action @ col for col in modes.T])
    rhs = modes*square
    residual = abs(av-rhs).max(axis=0)/(abs(av).max(axis=0)+abs(rhs).max(axis=0))
    mv = np.column_stack([action.mass(col) for col in modes.T])
    rayleigh = (mv*av).sum(axis=0)/(mv*modes).sum(axis=0)
    return dict(divisions=divisions, free_dofs=len(v), count=count,
                frequency_Hz=(np.sqrt(square)/(2*np.pi)).tolist(),
                rayleigh_minus_Hz=((np.sqrt(rayleigh)-np.sqrt(square.astype(real)))
                                   /(2*np.pi)).astype(float).tolist(),
                first_rotated_error=rotation_error(action, modes[:, :1]),
                first_pair_rotated_error=(rotation_error(action, modes[:, :2])
                                          if count >= 2 else None),
                tensor_mass_gram_max=float(abs(modes.T @ mv-np.eye(count)).max()),
                tensor_relative=residual.astype(float).tolist(),
                assembled_mass_gram_max=float(abs(v.T @ (m @ v)-np.eye(count)).max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, default=3)
    parser.add_argument("--count", type=int, default=12)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
