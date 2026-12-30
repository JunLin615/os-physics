"""Integrate pressure times instantaneous temperature within each heat bin."""
import json
import math

import numpy as np

from .shoe_strip_mobile import _setup, _bath
from .shoe_strip_window import _kernel


def _times(a, b, order):
    """Split at vertex crossings and integrate in square-root time."""
    cross = ((a < 0) & (b > 0)) | ((b < 0) & (a > 0))
    roots = np.sqrt(np.unique(np.r_[0., a[cross]/(a[cross]-b[cross]), 1.]))
    x, w = np.polynomial.legendre.leggauss(order)
    for start, end in zip(roots, roots[1:]):
        for r, weight in zip(start+(x+1)*.5*(end-start), w):
            yield r*r, weight*r*(end-start)


def _product(q, powers, pressure, bath, width_m, time_order, *, duration_s=.001, start=0):
    bins = len(powers)
    if (type(start) is not int or not 0 <= start < bins or not 0 < duration_s < math.inf
            or len(pressure) != bins+1):
        raise ValueError("check exposure start bin, duration and pressure history")
    dt = duration_s/bins
    wave = np.linalg.norm(q, axis=1)
    net = np.zeros_like(powers)
    means = []
    for j, (a, b) in enumerate(zip(pressure, pressure[1:])):
        matrix = np.eye(len(q))
        rhs = powers[j].copy()
        mean = 0.
        for t, w in _times(a, b, time_order):
            B = w*bath((1-t)*a+t*b)
            mean += B[0, 0]
            # Lag t gives the local response. The j preceding bins
            # have endpoints at lags t ... t+j in units of dt.
            step = _kernel(wave, (np.arange(j+1)+t)*dt)[0]/10
            matrix += B*step[:, 0]
            prior = np.einsum("mj,jmc->mc", np.diff(step, axis=1), net[:j][::-1])
            rhs -= B @ prior
        net[j] = np.linalg.solve(matrix, rhs)
        means.append(float(.01**2*mean))
    window = np.sinc(q[:, 0]*width_m/math.pi)*(q[:, 1] == 0)
    window[1:] *= math.sqrt(2)
    h, integral = _kernel(wave, np.arange(bins+1)*dt)

    def read(kernel):
        return np.einsum("m,mj,jmc->c", window, np.diff(kernel, axis=1), net[::-1])/10

    # Subtract the cumulative response at the exposure start, retaining
    # prior net flux in the full history convolution.
    elapsed = bins-start
    if start:
        integral[:, elapsed:] -= integral[:, :start+1].copy()
    end, avg = read(h), read(integral)/(elapsed*dt)
    outgoing = (powers[start:, 0]-net[start:, 0]).sum(axis=0)*dt*.01**2
    return means, [dict(end_K=float(e), exposure_K=float(v), bath_J=float(w))
                   for e, v, w in zip(end, avg, outgoing)]


def compare(bins=4, level=1, ny=16, nz=4, order=16, slope=.01, width_m=.001, time_order=4):
    if type(time_order) is not int or time_order < 1:
        raise ValueError("positive integer time order required")
    meta, q, yz, faces, p, power = _setup(bins, level, ny, nz, order, slope, width_m)
    powers = np.stack([power, np.broadcast_to(power.mean(axis=0), power.shape)], axis=-1)

    def bath(values):
        return _bath(q, yz, faces, values, order, slope)

    means, (binned, uniform) = _product(q, powers, p, bath, width_m, time_order)
    return dict(meta, time_order=time_order, conductance_W_K=means, binned=binned, uniform=uniform)


if __name__ == "__main__":
    for n, k in ((1, 4), (4, 4), (8, 2), (8, 4), (8, 8)):
        print(json.dumps(compare(n, time_order=k), allow_nan=False))
