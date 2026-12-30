"""Check moving traction quadrature on the used seventh pulse's xz correction."""
import argparse
import json
from math import sqrt

import numpy as np
from scipy.linalg import eigvalsh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator
from scipy.special import roots_legendre

from .base_probe_arrival import ACC, TICKS
from .base_probe_arrival_corner import CORNER, GATES
from .base_probe_arrival_plane import END, _solve, line


def tensor(cells, order):
    """Apply differentiated 1D forms along the two axes without assembling a 2D matrix."""
    x, mx, gx, kx = line(.2, 2*cells, order)
    _, mz, gz, kz = line(.1, cells, order)
    mx, gx, kx = mx[1:], gx[1:, 1:], kx[1:, 1:]
    bound = 4*640*sum(eigvalsh(a, np.diag(m))[-1] for a, m in ((kx, mx), (kz, mz)))
    xx, zz = csr_matrix(kx/mx[:, None]), csr_matrix(kz/mz[:, None])
    left = csr_matrix(gx/mx[:, None]), csr_matrix(gx.T/mx[:, None])
    right = csr_matrix(gz.T/mz[:, None]), csr_matrix(gz/mz[:, None])

    def apply(vector):
        u, w = vector.reshape(2, len(mx), len(mz))
        a = 3*(xx @ u)+(zz @ u.T).T
        b = xx @ w+3*(zz @ w.T).T
        for dx, dz in zip(left, right, strict=True):
            a += dx @ (dz @ w.T).T
            b += dx @ (dz @ u.T).T
        return -640*np.stack((a, b)).ravel()

    size = 2*len(mx)*len(mz)
    return x[1:], mz, LinearOperator((size, size), matvec=apply, dtype=float), bound


def projection(cells, order, times, top_mass):
    """Integrate each retarded quadratic up to its front before diagonal mass inversion."""
    x, mass, _, _ = line(.2, 2*cells, order)
    speed = sqrt(1920.)
    h = .1/cells
    nodes = x[:order+1]/h
    points, weights = roots_legendre((order+4)//2)
    points, weights = (points+1)/2, weights/2
    slopes = np.diff(ACC[0])*1000/np.diff(TICKS)
    result = np.zeros((len(times), len(x)))
    for start, jerk in zip(np.array(TICKS[:-1])/10000, np.diff(slopes, prepend=0.), strict=True):
        for sign, delay in ((1, 0.), (-1, .2/speed)):
            front = (times-start-delay)*speed/h
            # Same stretches on the reflected branch, running from x=L backwards.
            target = result if sign == 1 else result[:, ::-1]
            scale = sign*640*jerk*h**3/(2*speed**3*top_mass)
            for cell in range(2*cells):
                u = front-cell
                begin = np.searchsorted(u, 0., side="right")
                if begin == len(u):
                    break
                length = np.minimum(u[begin:], 1.)
                r = np.outer(length, points)
                values = (u[begin:, None]-r)**2*weights
                for a, node in enumerate(nodes):
                    others = np.delete(nodes, a)
                    shape = np.prod((r[:, :, None]-others)/(node-others), axis=2)
                    target[begin:, cell*order+a] += scale*length*np.sum(values*shape, axis=1)
    return np.stack((np.zeros_like(result[:, 1:]), result[:, 1:]/mass[1:]))


def study(cells=10, order=4, step_us=5, nodal=False):
    # For a causal control, add shifted copies of the whole side load.
    # Time translation commutes with the recurrence and the continuous lag.
    delays = np.array([40, 50, 60])
    if GATES.max()-delays.min() >= END*1e6:
        raise ValueError("delayed pulse can affect the actual gates")
    windows = [GATES]+[GATES-k*d for d in delays for k in (1, 2, 3)]
    means, number = _solve(cells, order, step_us, False, np.vstack(windows), CORNER,
                           z_plane=True, project=None if nodal else projection, assemble=tensor)
    values = means[:len(GATES)]
    copies = means[len(GATES):].reshape(len(delays), 3, *values.shape)
    defects = np.einsum("j,ijkm->ikm", [-3., 3., -1.], copies)
    return dict(cells=[2*cells, cells], degree=order, step_us=step_us, nodal=nodal,
                stability_number=number, gates_us=GATES.tolist(), xz_side_m=values.tolist(),
                delay_us=delays.tolist(), causal_difference_m=defects.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=10)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--step-us", type=int, default=5)
    parser.add_argument("--nodal", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
