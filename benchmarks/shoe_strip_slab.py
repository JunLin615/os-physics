"""Independent graded-depth transient with a uniform linear face bath."""
import json
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import exprel

from .shoe_strip_window import _energy, _response


def slab(depth, bath_W_m2K):
    """Insulated rear. Return conductivity-scaled step and time integral."""
    if type(depth) is not int or depth < 1 or not 0 <= bath_W_m2K < math.inf:
        raise ValueError("positive integer layer count and nonnegative finite bath required")
    dx = np.diff(.02*np.linspace(0., 1., depth+1)**2)
    mass = .5e6*(np.r_[0., dx]+np.r_[dx, 0.])
    conductance = 10./dx
    diagonal = np.r_[bath_W_m2K, conductance]+np.r_[conductance, 0.]
    rate, modes = eigh_tridiagonal(diagonal/mass, -conductance/np.sqrt(mass[1:]*mass[:-1]))
    if not bath_W_m2K:
        rate[0] = 0.
    elif rate[0] <= 0:
        raise RuntimeError("unresolved slowest bath eigenvalue")
    weights = 10.*modes[0]**2/mass[0]

    def kernel(q, lag):
        rates = rate[:, None]+1e-5*q**2
        step, integral = [], []
        for t in lag:
            z = t*rates
            phi = exprel(-z)
            # Integrate (1-exp(-rate*t))/rate, including the zero mode.
            small = z < 1e-3
            second = np.divide(1-phi, z, where=~small, out=np.zeros_like(z))
            r = z[small]
            second[small] = .5-r*(1/6-r*(1/24-r/120))
            step.append(t*(weights @ phi))
            integral.append(t*t*(weights @ second))
        return np.array(step).T, np.array(integral).T

    return kernel


def compare(bins=8, level=1, modes=128, divisions=1, width_m=.001,
            depths=(32, 64, 128), baths=(0., 5000.)):
    energy, report = _energy(bins, level, modes, divisions, width_m)
    uniform = energy.sum(axis=1, keepdims=True)

    def solve(kernel):
        return dict(binned=_response(energy, width_m, .001, kernel),
                    uniform=_response(uniform, width_m, .001, kernel))

    results = [dict(depth=d, bath_W_m2K=h, **solve(slab(d, h))) for d in depths for h in baths]
    return dict(report, half_space=_response(energy, width_m, .001), slab=results)


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
