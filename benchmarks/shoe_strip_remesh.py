"""Conservative transverse remeshing of the z-averaged first friction pulse."""
import json
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import erf

from .shoe_strip_balance import compare as balance
from .shoe_strip_local import _source


def _deposit(axis, y, energy):
    """Piecewise linear weights preserving the resultant and first moment."""
    if y.min() < axis[0] or y.max() > axis[-1]:
        raise ValueError("uncovered source coordinates")
    i = np.clip(np.searchsorted(axis, y)-1, 0, len(axis)-2)
    fraction = (y-axis[i])/(axis[i+1]-axis[i])
    return (np.bincount(i, energy*(1-fraction), minlength=len(axis))
            +np.bincount(i+1, energy*fraction, minlength=len(axis)))


def _window(axis, width):
    """Integral weights of the P1 trace divided by window width."""
    length = np.diff(axis)
    part = np.clip(width-axis[:-1], 0., length)
    right = part**2/(2*length)
    return (np.r_[part-right, 0.]+np.r_[0., right])/width


def _modes(axis):
    h = np.diff(axis)
    mass = (np.r_[0., h]+np.r_[h, 0.])/2
    diag = (np.r_[0., 1/h]+np.r_[1/h, 0.])/mass
    offdiag = -1/(h*np.sqrt(mass[:-1]*mass[1:]))
    values, vectors = eigh_tridiagonal(diag, offdiag)
    # Insulated constant mode has exactly zero rate.
    values[0] = 0.
    return np.sqrt(values), vectors/np.sqrt(mass[:, None])


def compare(count=32, power=1., order=32, width_m=.001, divisions=2, level=2):
    """Semi-discrete y, continuous x. Mean over z with insulated edges."""
    if (type(count) is not int or count < 1 or not 0 < power < math.inf
            or type(order) is not int or order < 1 or not 0 < width_m <= .01):
        raise ValueError("positive counts, exponent and valid observation width required")
    axis = .01*np.linspace(0., 1., count+1)**power
    if np.any(np.diff(axis) <= 0):
        raise ValueError("lost mesh spacing")
    row = balance(divisions, level)
    load = np.zeros_like(axis)
    total = moment = 0.
    for y, energy in _source(row, order):
        load += _deposit(axis, y, energy)
        moment += y @ energy
        total += energy.sum()
    q, V = _modes(axis)
    coeff = (_window(axis, width_m) @ V)*(V.T @ load)/(.01*.001)
    d = .0001
    rate = np.hypot(1., q*d)/d
    implicit = coeff @ (1/(rate*np.tanh(.02*rate)))/10.
    continuous = coeff @ np.r_[2*d/math.sqrt(math.pi), erf(q[1:]*d)/q[1:]]/10.
    return dict(count=count, power=power, order=order, width_m=width_m,
                divisions=divisions, level=level, pair_exceeded=row["pair_exceeded"],
                total_J=float(total), residual_J=float(load.sum()-total),
                residual_Jm=float(axis @ load-moment), implicit_K=float(implicit),
                half_space_K=float(continuous))


if __name__ == "__main__":
    for n, power, order in ((2, 1., 32), (16, 1., 32), (64, 1., 32), (64, 2., 32),
                            (64, 2., 96), (128, 2., 96), (256, 2., 96)):
        print(json.dumps(compare(n, power, order), allow_nan=False))
