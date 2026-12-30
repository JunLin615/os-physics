"""Independent damped volume propagation for the used eighth observation."""
import argparse
import json

import numpy as np
from scipy.fft import dct
from scipy.linalg import expm

from .base_probe_arrival_plane import readout
from .base_probe_arrival_volume import operator, polynomial
from .base_probe_wave_axes import transfer
from .base_probe_wave_drag import ACCEL, DRAG, EDGES, INITIAL, POINT, SIZE, TAU, TIMES, green


def augmented(square, tau):
    """Direct response including critical and overdamped polynomial nodes."""
    gen = np.diag(np.ones(5), 1)
    gen[1, 1:3] = [-1/tau, 1/tau]
    gen[3, 2:4] = [-square, -DRAG]
    state = np.zeros((6, 3))
    saved = [state[0]]
    cuts = sorted(t for t in set(EDGES) | set(TIMES) if t <= EDGES[-1])
    for lo, hi in zip(cuts, cuts[1:]):
        a, b = -np.array([np.interp([lo, hi], TIMES, drive) for drive in ACCEL]).T
        state[4:] = a, (b-a)/(hi-lo)
        state = expm((hi-lo)*gen) @ state
        if hi in EDGES:
            saved.append(state[0])
    return np.diff(saved, axis=0).T/np.diff(EDGES)


def responses(omega, tau):
    low = omega <= DRAG
    values = np.empty((3, len(EDGES)-1, len(omega)))
    if not low.all():
        values[:, :, ~low] = transfer(omega[~low]**2, tau)
    for j in np.flatnonzero(low):
        values[:, :, j] = augmented(omega[j]**2, tau)
    return values


def study(axial=6, cells=3, order=3, extra=0):
    system = operator(cells, order, axial, SIZE)
    y, z = [readout(cells, order, .1*q/l) for q, l in zip(POINT[1:], SIZE[1:], strict=True)]
    observe = np.outer(y, z)[None]
    omega, series, bound = polynomial(system, observe, EDGES[-1], extra, 3, 3)
    components = []
    for i, tau in enumerate(TAU):
        # responses includes the negative drive, as does the polynomial basis.
        coef = -dct(responses(omega, tau), type=2)/len(omega)
        coef[:, :, 0] *= .5
        components.append(np.einsum("dgm,dm->gd", coef, series[:, :, 0, i]))
    by_axis = np.stack(components, axis=1)
    memory = -np.diff(np.exp(-EDGES[:, None]/TAU), axis=0)*INITIAL*TAU/np.diff(EDGES)[:, None]
    delta = by_axis.sum(axis=2)+memory-green(48)
    return dict(cells=[axial, cells, cells], order=order, count=len(omega),
                polynomial_error_m=float(max(np.finfo(float).tiny, bound[0]*abs(ACCEL).max(axis=1).sum())),
                by_axis_m=by_axis.tolist(), minus_green_m=delta.tolist(),
                norms_m=np.linalg.norm(delta, axis=1).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axial", type=int, default=6)
    parser.add_argument("--cells", type=int, default=3)
    parser.add_argument("--order", type=int, default=3)
    parser.add_argument("--extra", type=int, default=0)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
