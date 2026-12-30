"""First possible stop engagement for the synthetic free axial continuum."""
import argparse
import json
import math

from scipy.optimize import brentq


def rise_bounds(t, modes=8, background=4000.):
    """Mean rise of the detached rod, plus a positive-series tail estimate."""
    if (type(modes) is not int or modes < 1 or not 0 < background < math.inf
            or not 0 <= t < math.inf):
        raise ValueError("positive modes and conductance, nonnegative time required")
    bi = background*.02/10
    fourier = 1e-5*t/.02**2
    terms = []
    for n in range(modes):
        root = brentq(lambda x: (n*math.pi+x)*math.sin(x)-bi*math.cos(x), 0., math.pi/2)
        mu = n*math.pi+root
        weight = 2*math.sin(root)**2/(mu*(mu+math.sin(root)*math.cos(root)))
        terms.append(weight*math.exp(-mu*mu*fourier))
    upper = 20*(1-math.fsum(terms))
    tail = 20*math.exp(-(modes*math.pi)**2*fourier)
    return max(0., upper-tail), max(0., upper)


def study(modes=8):
    # Fixed 4000 W/(m² K) case. Positive modal weights ensure monotonicity.
    lo, hi = rise_bounds(2.5, modes)
    def first(side):
        return brentq(lambda t: rise_bounds(t, modes)[side]-5, 0., 100.)
    return dict(modes=modes, free_mean_K=[lo, hi], free_gap_m=[2e-6-4e-7*hi, 2e-6-4e-7*lo],
                onset_s=sorted([first(1), first(0)]), end_contact_excluded=hi < 5.)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--modes", type=int, default=8)
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
