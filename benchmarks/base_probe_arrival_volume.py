"""Three-dimensional Lobatto controls for the mixed seventh-pulse contrasts."""
import argparse
import json
from math import acosh, ceil, exp, pi, sinh, sqrt

import numpy as np
from scipy.fft import dct
from scipy.linalg import eigvalsh
from scipy.sparse import csr_matrix

from .base_probe_arrival import ACC, TAU, TICKS
from .base_probe_arrival_mixed import GATES, YS, ZS
from .base_probe_arrival_plane import line, readout


def operator(cells, order):
    """Physical coordinates, clamped root, natural free faces, diagonal quadrature."""
    if type(order) is not int or order < 1 or type(cells) is not int or cells < 1:
        raise ValueError("positive cell count and degree required")
    mass, stiffness, skew, edges = [], [], [], []
    bound = 0.
    for i, count in enumerate((2*cells, cells, cells)):
        _, m, g, k = line(.1*count/cells, count, order)
        if i == 0:
            m, g, k = m[1:], g[1:, 1:], k[1:, 1:]
        bound += eigvalsh(k, np.diag(m))[-1]
        mass.append(m)
        stiffness.append(csr_matrix(k/m[:, None]))
        skew.append(csr_matrix((g-g.T)/m[:, None]))
        shape = [1, 1, 1]
        shape[i] = len(m)
        edges.append((np.diag(g+g.T)/m).reshape(shape))

    def along(matrix, i, v):
        a = np.moveaxis(v, i, 0)
        b = matrix @ a.reshape(a.shape[0], -1)
        return np.moveaxis(b.reshape(a.shape), 0, i)

    def apply(u):
        out = np.zeros_like(u)
        derivative = [along(skew[i], i, u[i]) for i in range(3)]
        for i in range(3):
            for j in range(3):
                out[i] += (3 if i == j else 1)*along(stiffness[j], j, u[i])
            j, k = (i+1) % 3, (i+2) % 3
            out[i] += .5*(edges[i]*(edges[j]*u[j]+edges[k]*u[k])
                          -along(skew[i], i, derivative[j]+derivative[k]))
        return 640*out

    return apply, np.einsum("i,j,k->ijk", *mass), sqrt(5*640*bound)


def coefficients(omega, acceleration):
    """Lagged modal displacement per mode of unit participation, averaged by gate."""
    cut = np.array(TICKS)/10000
    jumps = np.diff(np.diff(acceleration)/10/np.diff(cut), prepend=0.)
    gates = np.array(GATES)*1e-6
    area = np.zeros((*gates.shape, len(omega)))
    for start, jump in zip(cut[:-1], jumps, strict=True):
        s = np.maximum(gates[..., None]-start, 0.)
        decay = np.exp(-s/TAU)
        cosine = (np.cos(omega*s)+omega*TAU*np.sin(omega*s)-decay)/(1+(omega*TAU)**2)
        ramp = s*s/2-TAU*s+TAU**2*(1-decay)
        area += jump*(ramp-(1-decay-cosine)/omega**2)/omega**2
    return (area[:, 1]-area[:, 0])/np.diff(gates)


def sensors(cells, order):
    a, b = (readout(cells, order, z/1000) for z in ZS)
    u, v, w = (readout(cells, order, y/1000) for y in YS)
    return np.array([np.outer(d, a-b) for d in (u-v, u-w)])


def study(cells=4, order=4, extra=0):
    apply, mass, upper = operator(cells, order)
    observe = sensors(cells, order)
    duration = GATES[-1][1]*1e-6
    phase = upper*duration
    if type(extra) is not int or extra < 0:
        raise ValueError("extra polynomial nodes must be nonnegative")
    count = ceil(.65*phase)+40+extra
    omega = upper*np.sin((np.arange(count)+.5)*pi/(2*count))
    pieces = []
    for axis, drive in enumerate(ACC):
        coef = dct(coefficients(omega, drive), type=2)/count
        coef[:, 0] *= .5
        old = np.zeros((3, *mass.shape))
        current = old.copy()
        current[axis] = -1.
        moments = []
        for i in range(count):
            moments.append(np.einsum("ijk,ljk->li", current[:2, -1], observe))
            if i+1 < count:
                new = current-(2/upper**2)*apply(current)
                old, current = current, new if not i else 2*new-old
        pieces.append(np.einsum("gi,ijk->jgk", coef, moments))
    alpha = acosh(2*count/phase)
    tail = 4*exp(phase*sinh(alpha)-2*count*alpha)/(1-exp(-2*alpha))
    norm = np.sqrt((observe**2/mass[-1]).sum(axis=(1, 2))*mass.sum())
    error = norm*tail*(duration**2/2)*sum(max(map(abs, d))/10 for d in ACC)
    error = np.maximum(error, np.finfo(float).tiny)
    values = np.sum(pieces, axis=0)
    return dict(cells=[2*cells, cells, cells], order=order, nodes=count, upper_rad_s=upper,
                gates_us=GATES, y_mm=YS[1:], contrast_m=values.tolist(),
                by_drive_m=np.array(pieces).tolist(), polynomial_error_m=error.tolist(),
                first_minus_second_m=(values[0]-values[1]).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=4)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--extra", type=int, default=0)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
