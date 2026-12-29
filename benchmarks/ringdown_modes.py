"""Attribute triangular-pulse exposure shifts to frequency and modal gain."""
import json

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.sparse.linalg import eigsh

from os_physics.solid_modes import _sparse_system
if __package__:
    from .pulse_planes import T, pulse
else:
    from pulse_planes import T, pulse


def kernel(w):
    """Mean relative response per unit participation to a unit triangular pulse."""
    damping = (2 + 2e-6*w*w)/2
    if np.any(w <= damping):
        raise ValueError("use underdamped modes")
    wd = np.sqrt(w*w - damping*damping)
    pole = -damping + 1j*wd
    pulse_integral = np.expm1(pole*T)**2 / (T*pole**2)
    shutter = np.expm1(pole*T/4) / (pole*T/4)
    return -(pulse_integral * shutter).imag / wd


def beam():
    beta = brentq(lambda b: np.cosh(b)*np.cos(b)+1, 1., 2.)
    w = beta**2 * .02/.12**2 * np.sqrt(70e9/(12*2700))
    c = (np.cosh(beta)+np.cos(beta))/(np.sinh(beta)+np.sin(beta))

    def mode(x):
        a = beta*x
        return np.cosh(a)-np.cos(a)-c*(np.sinh(a)-np.sin(a))

    gain = (mode(.25)-mode(1.))*quad(mode,0.,1.)[0]/quad(lambda x: mode(x)**2,0.,1.)[0]
    return dict(model="Euler-Bernoulli", frequency_Hz=w/(2*np.pi), gain=gain,
                first_rad=np.arctan2(gain*kernel(w),.09))


def solid(n, count=6):
    case = pulse(4,n)
    free, k, m, full, total = _sparse_system(**case["structure"])
    w2, vectors = eigsh(k, k=count, M=m, sigma=0., v0=np.ones(len(free)))
    w = np.sqrt(w2)
    force = (full @ np.tile([0.,0.,1.], full.shape[0]//3))[free]
    participation = vectors.T @ force
    ids = np.asarray(case["observe"])[[6,9]]
    probe = np.zeros(full.shape[0])
    probe[3*ids+2] = [1.,-1.]
    gain = (probe[free] @ vectors)*participation
    shift = gain*kernel(w)
    return dict(model="tetrahedra", n=n, count=count, frequency_Hz=w[0]/(2*np.pi),
                gain=gain[0], effective_mass_fraction=participation[0]**2/total,
                first_rad=np.arctan2(shift[0],.09), combined_rad=np.arctan2(shift.sum(),.09))


def study():
    coarse = solid(1)
    for row in (coarse, solid(2), solid(3), beam()):
        held = np.arctan2(coarse["gain"]*kernel(2*np.pi*row["frequency_Hz"]),.09)
        yield dict(row, frequency_change_rad=held-coarse["first_rad"],
                   gain_change_rad=row["first_rad"]-held)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
