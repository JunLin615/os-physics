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


def operator(cells, order, axial=None, lengths=(.2, .1, .1)):
    """Physical coordinates, clamped root, natural free faces, diagonal quadrature."""
    if type(order) is not int or order < 1 or type(cells) is not int or cells < 1:
        raise ValueError("positive cell count and degree required")
    if axial is None:
        axial = 2*cells
    if type(axial) is not int or axial < 1:
        raise ValueError("positive axial count required")
    if np.shape(lengths) != (3,) or not np.all(np.isfinite(lengths)) or min(lengths) <= 0:
        raise ValueError("positive box dimensions required")
    mass, stiffness, skew, edges = [], [], [], []
    bound = 0.
    for i, count in enumerate((axial, cells, cells)):
        _, m, g, k = line(lengths[i], count, order)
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


def controls(observe, cells, order):
    """Extract fully pre-arrival nodal rectangles, anchored at the section centre."""
    if cells*order % 2:
        raise ValueError("nodal controls require a centre node")
    points = line(.1, cells, order)[0]
    centre = len(points)//2
    distance = np.minimum(points, .1-points)
    first = np.sqrt(.2**2+distance[:, None]**2+distance[None, :]**2)/sqrt(1920)
    masks = first > np.array(GATES)[:, 1, None, None]*1e-6
    weights = masks[None]*observe[:, None]
    # Apply a second difference against the centre at each selected node.
    weights[:, :, centre, :] -= weights.sum(axis=2)
    weights[:, :, :, centre] -= weights.sum(axis=3)
    return weights


def polynomial(system, observe, duration, extra, inputs, outputs):
    """Negative uniform drives to tip readouts in a Chebyshev basis."""
    apply, mass, upper = system
    phase = upper*duration
    contraction = "ijk,ljk->li" if mass.ndim == 3 else "ij,lj->li"
    if type(extra) is not int or extra < 0:
        raise ValueError("extra polynomial nodes must be nonnegative")
    count = ceil(.65*phase)+40+extra
    omega = upper*np.sin((np.arange(count)+.5)*pi/(2*count))
    series = []
    for axis in range(inputs):
        old = np.zeros((mass.ndim, *mass.shape))
        current = old.copy()
        current[axis] = -1.
        moments = []
        for i in range(count):
            moments.append(np.einsum(contraction, current[:outputs, -1], observe))
            if i+1 < count:
                new = current-(2/upper**2)*apply(current)
                old, current = current, new if not i else 2*new-old
        series.append(moments)
    alpha = acosh(2*count/phase)
    tail = 4*exp(phase*sinh(alpha)-2*count*alpha)/(1-exp(-2*alpha))
    norm = np.sqrt((observe**2/mass[-1]).sum(axis=tuple(range(1, mass.ndim)))*mass.sum())
    return omega, np.asarray(series), norm*tail*(duration**2/2)


def propagate(system, observe, duration, modal_means, extra, drives=ACC):
    """Apply gate-mean modal responses to given tip functionals on one system."""
    omega, series, bound = polynomial(system, observe, duration, extra, len(drives), 2)
    count = len(omega)
    pieces = []
    for drive, moments in zip(drives, series, strict=True):
        coef = dct(modal_means(omega, drive), type=2)/count
        coef[:, 0] *= .5
        pieces.append(np.einsum("gi,ijk->jgk", coef, moments))
    error = bound*sum(max(map(abs, d))/10 for d in drives)
    error = np.maximum(error, np.finfo(float).tiny)
    return np.array(pieces), error, count


def study(cells=4, order=4, extra=0, axial=None, split=False):
    if axial is None:
        axial = 2*cells
    apply, mass, upper = operator(cells, order, axial)
    observe = sensors(cells, order)
    if split:
        rows = controls(observe, cells, order)
        observe = np.concatenate((observe, rows.reshape(-1, *observe.shape[1:])))
    pieces, error, count = propagate((apply, mass, upper), observe, GATES[-1][1]*1e-6,
                                     coefficients, extra)
    values = np.sum(pieces, axis=0)
    diagnostics = {}
    if split:
        # Extra sensors are ordered by rectangle, then by matching gate.
        early = values[2:].reshape(2, len(GATES), len(GATES), 2)
        early = np.einsum("ijjk->ijk", early)
        values = values[:2]
        diagnostics = dict(prearrival_m=early.tolist(), remainder_m=(values-early).tolist(),
                           prearrival_polynomial_error_m=error[2:].reshape(2, -1).tolist())
    return dict(cells=[axial, cells, cells], order=order, nodes=count, upper_rad_s=upper,
                gates_us=GATES, y_mm=YS[1:], contrast_m=values.tolist(),
                by_drive_m=pieces[:, :2].tolist(), polynomial_error_m=error[:2].tolist(),
                first_minus_second_m=(values[0]-values[1]).tolist(), **diagnostics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=4)
    parser.add_argument("--axial", type=int)
    parser.add_argument("--split", action="store_true")
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--extra", type=int, default=0)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
