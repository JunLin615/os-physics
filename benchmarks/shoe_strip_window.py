"""Continuous depth response to binned friction heat in a fixed sensor strip."""
import json
import math

import numpy as np
from scipy.special import erf, gammainc

from .shoe_strip_balance import stroke
from .shoe_strip_pulse import pulse


def _kernel(q, lag):
    """Surface step response times conductivity, and its primitive."""
    d = np.sqrt(1e-5*lag)
    wave = q[1:, None]
    z = wave*d
    h = np.vstack((2*d/np.sqrt(math.pi), erf(z)/wave))
    # Integral from 0 to lag of erf(q sqrt(alpha*t))/q.
    primitive = np.vstack((h[0]*lag*(2/3),
                           (z*z*erf(z)-.5*gammainc(1.5, z*z))/(1e-5*wave**3)))
    return h, primitive


def _response(energy, width_m, duration_s, kernel=_kernel):
    count, bins = energy.shape
    q = math.pi*np.arange(count)/.01
    weights = np.sinc(q*width_m/math.pi)
    weights[1:] *= 2
    times = np.linspace(0., duration_s, bins+1)
    power = energy*(bins/duration_s)
    flux = weights[:, None]*power/(.01**2)
    h, integral = kernel(q, times[::-1])
    return dict(end_K=float((flux*(h[:, :-1]-h[:, 1:])).sum()/10),
                exposure_K=float((flux*(integral[:, :-1]-integral[:, 1:])).sum()/(10*duration_s)))


def _energy(bins, level, modes, divisions, width_m):
    if (type(modes) is not int or modes < 0 or not 0 < width_m <= .01
            or type(bins) is not int or bins < 1):
        raise ValueError("check bins, mode count and width")
    rows = stroke([0., -.04e-6, .12e-6], divisions, 1, entry=True, ramp=True,
                  rock_rad=[-2e-5, 2e-5, -2e-5])
    q = math.pi*np.arange(modes+1)/.01
    energy = np.zeros((modes+1, bins))

    def sample(yz, heat):
        energy[:] += np.outer(np.cos(q*yz[0]), heat)

    deposit, _, reference = pulse(rows, bins, level, sample=sample)
    return energy, dict(
        bins=bins, level=level, modes=modes, divisions=divisions, width_m=width_m,
        energy_J=float(energy[0].sum()), pair_exceeded=any(r["pair_exceeded"] for r in rows),
        projection_defect_J=float(abs(energy[0]-deposit.sum(axis=1)).sum()),
        split_defect_J=float(abs(deposit.sum(axis=0)-reference).sum()))


def compare(bins=4, level=1, modes=128, divisions=1, width_m=.001):
    """Frozen final stroke, insulated y and z edges, semi-infinite depth."""
    energy, report = _energy(bins, level, modes, divisions, width_m)
    return dict(report, binned=_response(energy, width_m, .001),
                uniform=_response(energy.sum(axis=1, keepdims=True), width_m, .001))


if __name__ == "__main__":
    for n, k, m in ((4, 1, 128), (8, 1, 128), (8, 1, 256), (8, 2, 128), (8, 2, 256)):
        print(json.dumps(compare(n, k, m), allow_nan=False))
