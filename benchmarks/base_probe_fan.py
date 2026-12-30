"""Spread admissible tip tractions in both transverse directions."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json

import numpy as np

from .base_probe_compliance import potential


def work(v, w):
    """Rational stress product over the common part of two skew prisms."""
    y, z = (abs(a-b) for a, b in zip(v, w, strict=True))
    width = Q(1, 50)
    stop = min(Q(1, 5), width/max(y, z)) if y or z else Q(1, 5)
    volume = stop*(width**2-width*(y+z)*stop/2+y*z*stop**2/3)
    dot = 1+v[0]*w[0]+v[1]*w[1]
    trace = (1+v[0]**2+v[1]**2)*(1+w[0]**2+w[1]**2)
    return 2500**2*volume*(dot**2-trace/Q(5))/960000


def fan(count=5, scale=10**9, *, component="z"):
    """Propose weights in binary64, repair all three traction equations exactly."""
    if type(count) is not int or count < 2 or type(scale) is not int or scale < 1:
        raise ValueError("need at least two directions per axis and a positive integer scale")
    if component not in ("y", "z"):
        raise ValueError("require y or z traction")
    target = (0, int(component == "y"), int(component == "z"))
    axis = [Q(2*i, 5*(count-1)) for i in range(count)]
    rays = [(a-Q(1, 20), b-Q(3, 20)) for a, b in product(axis, repeat=2)]
    gram = [[work(v, w) for w in rays] for v in rays]
    traction = [[Q(1)]*len(rays), *map(list, zip(*rays))]
    A = np.array(traction, dtype=float)
    K = np.block([[np.array(gram, dtype=float), A.T], [A, np.zeros((3, 3))]])
    rhs = np.zeros(len(K))
    rhs[-3:] = target
    trial = np.linalg.solve(K, rhs)[:-3]
    c = [Q(round(float(t)*scale), scale) for t in trial]

    def defects():
        return [value-sum(a*b for a, b in zip(row, c, strict=True))
                for value, row in zip(target, traction, strict=True)]

    dx, dy, dz = defects()
    # Use the lower corner and two neighboring corners of the slope rectangle.
    cy = (dy-rays[0][0]*dx)/(axis[-1]-axis[0])
    cz = (dz-rays[0][1]*dx)/(axis[-1]-axis[0])
    c[-count] += cy
    c[count-1] += cz
    c[0] += dx-cy-cz
    if any(defects()):
        raise ArithmeticError("failed traction repair")
    energy = sum(c[i]*c[j]*g for i, row in enumerate(gram) for j, g in enumerate(row))
    if energy <= 0:
        raise ArithmeticError("nonpositive work")
    return energy, rays, c


def compare(n=4, count=5):
    lower = potential(n)
    upper, rays, c = fan(count)
    if not 0 <= lower <= upper:
        raise ArithmeticError("inconsistent continuum bracket")
    return dict(n=n, count=count, lower_m_N=str(lower), upper_m_N=str(upper),
                approximate_m_N=[float(lower), float(upper)],
                strips=[dict(slope_y=str(y), slope_z=str(z), weight=str(a))
                        for (y, z), a in zip(rays, c, strict=True)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=4)
    p.add_argument("--count", type=int, nargs="+", default=[2, 5, 9])
    args = p.parse_args()
    for count in args.count:
        print(json.dumps(compare(args.n, count), allow_nan=False))
