"""Split the frozen mass-damping change by frequency at zero bulk damping."""
import argparse
import json
from math import fsum

import numpy as np
from scipy.linalg import expm

from .fixture_mass_contour import modal_system
from .fixture_ramp_laplace import initial_problem


def primitive(eigen, alpha, duration, t):
    """Per-mode primitive from an augmented undamped and difference system."""
    # Time x = t / duration. Responses are divided by duration squared.
    a = np.zeros((len(eigen), 7, 7))
    omega = np.sqrt(eigen)*duration
    a[:, 0, 1] = a[:, 2, 3] = omega
    a[:, 1, 0] = a[:, 3, 2] = -omega
    a[:, 1, 5] = 1.
    a[:, 3, 1] = a[:, 3, 3] = -alpha*duration
    a[:, 4, 2] = 1.
    a[:, 5, 6] = 1.
    return expm(a*(t/duration))[:, 4, 6]*duration**3/omega


def discrete(eigen, alpha, duration, steps, gate):
    """Newmark modal difference, integrated on the clipped gate."""
    u, v, a, du, dv, da, area = np.zeros((7, len(eigen)))
    h = duration/steps
    b, c = h/2, (h/2)**2
    for i in range(steps):
        if i*h >= gate[1]:
            break
        trial, speed = u+h*v+c*a, v+b*a
        a = (float(i+1)/steps-eigen*trial)/(1+c*eigen)
        u, v = trial+c*a, speed+b*a
        trial, speed = du+h*dv+c*da, dv+b*da
        da = (-alpha*(v+speed)-eigen*trial)/(1+b*alpha+c*eigen)
        new_speed = speed+b*da
        left, right = max(0., gate[0]-i*h), min(h, gate[1]-i*h)
        if right > left:
            mid = .5*(left+right)
            area += (right-left)*(du+mid*dv+(new_speed-dv)/(2*h)*(mid**2+(right-left)**2/12))
        du, dv = trial+c*da, new_speed
    return area/(gate[1]-gate[0])


def split(eigen, weights, alpha, duration, gate, steps, cuts):
    y = [primitive(eigen, alpha, duration, t) for t in gate]
    exact = weights*(y[1]-y[0])/(gate[1]-gate[0])
    frequency = np.sqrt(eigen)/(2*np.pi)
    labels = np.searchsorted(cuts, frequency, side="right")

    def summarize(mask, result):
        values = exact[mask]
        errors = result[mask]-values
        return dict(modes=len(values), reference_nrad=fsum(values), discrete_nrad=fsum(result[mask]),
                    error_nrad=fsum(errors), absolute_error_sum_nrad=fsum(abs(errors)))

    for n in steps:
        result = weights*discrete(eigen, alpha, duration, n, gate)
        yield dict(steps=n, total=summarize(labels >= 0, result),
                   bands=[summarize(labels == i, result) for i in range(len(cuts)+1)])


def check(steps=(32, 64, 128, 256, 512, 1024), cuts=(1.e6, 2.e6, 3.e6, 4.e6)):
    if (not steps or any(type(n) is not int or n < 1 for n in steps)
            or not np.all(np.isfinite(cuts)) or not np.all(np.diff([0., *cuts]) > 0)):
        raise ValueError("positive step counts and increasing positive frequencies required")
    p = initial_problem()
    if "unresolved" in p:
        return p
    mass, k, _, load, probe, duration = p["args"]
    eigen, _, _, f, g = modal_system(mass, k, p["bulk"], load, probe)
    if eigen[0] <= 0:
        return dict(unresolved="positive supported eigenvalues required")
    rows = split(eigen, .01*f*g, 635.18, duration, p["gate"], steps, cuts)
    return dict(cuts_Hz=cuts, gate_s=p["gate"], alpha_per_s=635.18, beta_s=0., rows=list(rows))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, nargs="+", default=[32, 64, 128, 256, 512, 1024])
    p.add_argument("--cuts", type=float, nargs="+", default=[1.e6, 2.e6, 3.e6, 4.e6])
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
