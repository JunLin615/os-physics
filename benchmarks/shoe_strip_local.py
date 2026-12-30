"""Project balanced friction density directly onto insulated lateral modes."""
import json
import math

import numpy as np
from scipy.special import erf, roots_legendre

from os_physics.contact_heat import _positive

from .shoe_strip_balance import compare as balance
from .shoe_strip_depth import compare as temperatures


def _source(row, order):
    """Reintegrate the clipped continuous endpoint loss by triangle Duffy quadrature."""
    yz = np.array(row["yz_m"])
    p, trial = np.array(row["signed_Pa"]), np.array(row["trial_Pa"])
    t, weights = roots_legendre(order)
    a, b = np.meshgrid((t+1)/2, (t+1)/2)
    shape = np.column_stack((1-a.ravel(), (a*(1-b)).ravel(), (a*b).ravel()))
    w = (a*np.outer(weights, weights)/4).ravel()
    for face in np.array(row["local_faces"]):
        jac = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
        for tri in _positive(p[face]):
            N = shape @ tri
            cap = row["mu"]*np.maximum(0., N @ p[face])
            loss = cap*np.maximum(0., np.linalg.norm(N @ trial[face], axis=1)-cap)/1e12
            yield N @ yz[face, 0], loss*w*abs(np.linalg.det(tri))*jac


def compare(modes=128, order=24, width_m=.001, divisions=2, level=2):
    """Mean over y in [0,width_m], all z. Power held constant through 1 ms."""
    if (type(modes) is not int or modes < 0 or type(order) is not int or order < 1
            or not 0 < width_m <= .01):
        raise ValueError("nonnegative modes, positive order and width in (0, 0.01] m required")
    row = balance(divisions, level)
    return _project(row, modes, order, width_m)


def _project(row, modes, order, width_m):
    q = math.pi*np.arange(modes+1)/.01
    energy = np.zeros_like(q)
    for y, loss in _source(row, order):
        for start in range(0, len(y), 256):
            part = slice(start, start+256)
            energy += np.cos(np.outer(q, y[part])) @ loss[part]
    # Response to constant flux. The lateral mode decreases the depth
    # penetration for BE, or weights the half-space time kernel by exp(-αq²t).
    d = .0001
    rate = np.hypot(1., q*d)/d
    resolvent = 1/(rate*np.tanh(.02*rate))
    kernel = np.r_[2*d/math.sqrt(math.pi), erf(q[1:]*d)/q[1:]]
    flux = energy*np.sinc(q*width_m/math.pi)/(.001*.01**2)
    flux[1:] *= 2
    return dict(modes=modes, order=order, width_m=width_m, divisions=row["divisions"], level=row["level"],
                pair_exceeded=row["pair_exceeded"], energy_J=float(energy[0]),
                load_difference_J=float(energy[0]-row["shear"]["loss_J"]),
                implicit_K=float(flux @ resolvent/10.), half_space_K=float(flux @ kernel/10.))


if __name__ == "__main__":
    for m, order in ((32, 16), (128, 16), (128, 48), (256, 48), (512, 96)):
        print(json.dumps(compare(m, order), allow_nan=False))
    print(json.dumps(temperatures(64, tensor_mass=True), allow_nan=False))
