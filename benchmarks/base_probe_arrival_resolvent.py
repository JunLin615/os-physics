"""All-frequency estimate for the causally continued seventh mixed pulse."""
import argparse
import json
from math import hypot, sqrt

import numpy as np

from .base_probe_arrival_reference import GATES_US, bounds, gate_factor

R = .25
S = 3.
K = np.array([1., 2., 4., 8., 16.])
C = np.array([-.05, .35, -.23, .51, -.08])
DURATION = 100.


def transfer(x):
    """Fourier amplitude about the causal cut. Infinite exponential tails here."""
    z = 1j*x
    return (1+z-np.exp(z))/x**2-sum(c*k/(k+z) for c, k in zip(C, K, strict=True))


def weight(x):
    return np.sqrt((1+(R*x)**2)*(S**2+x**2)/S)


def cover(count=10000):
    """Control every x=omega*h including zero and infinity in four intervals."""
    if type(count) is not int or count < 1:
        raise ValueError("positive grid count required")
    low, high = .01, 1024.
    # Q=F/x, |Q'| <= integral (1-u) u^2/2 du + rational derivatives.
    lipschitz = 1/24+sum(abs(C)/K**2)
    origin = weight(low)*(abs(1/6+sum(C/K))+low*lipschitz)
    small = np.linspace(low, 1., count+1)
    q = abs(transfer(small[:-1])/small[:-1])+lipschitz*np.diff(small)
    near = max(weight(small[1:])*q)
    # For x>=1 use P=xF. Bound dP/dlog(x), and weight/x^2 decreases.
    x = np.geomspace(1., high, count+1)
    difference = (3+sum(abs(C)*K)/2)*np.log(high)/count
    middle = max((abs(x[:-1]*transfer(x[:-1]))+difference)*weight(x[:-1])/x[:-1]**2)
    remainder = (2+sum(abs(C)*K**2))/high
    tail = (abs(1+sum(C*K))+remainder)*weight(high)/high**2
    # Renormalize each exponential on [0,100] to preserve the zero impulse.
    # For x<=1 use |1-exp(-100ix)| <= 100x, otherwise use <=2.
    finite = weight(1.)*sum(abs(C)*np.maximum(DURATION, 2*K)*np.exp(-DURATION*K)/(-np.expm1(-DURATION*K)))
    return np.array([origin, near, middle, tail]), finite


def study(radius_um=10., y_mm=10., z_mm=1., count=10000):
    radius, ry, rz = radius_um*1.e-6, y_mm*.001, z_mm*.001
    first, _, _, _ = bounds(radius, ry, rz, True)
    gates = np.array(GATES_US)*1.e-6
    age = np.maximum(gates-first, 0.)
    if DURATION*age.max() > first:
        raise ValueError("continued force must finish by the observation instant")
    parts, correction = cover(count)
    jerk = hypot(3250, 2000)
    speed = hypot(sqrt(1920)*3250, sqrt(640)*2000)/jerk
    scale = jerk*sqrt(.002*speed/.2)*(parts.max()+correction)
    norm = sqrt((1+radius/ry)*(1+radius/rz))/(2*radius)
    ratio = sqrt(3*(1-radius/ry+(radius/ry)**2))/radius
    mean = gate_factor(age, gates, 2.)
    moment = gate_factor(age, gates, 4.)
    delta2 = ratio**2*np.divide(moment, mean, out=np.zeros_like(mean), where=mean > 0)
    A, B = 1/(640*R**2), 1/(1600*R**2)
    p = np.sqrt(B*(A+delta2))
    q = np.sqrt(A+B+2*p)
    tangent = scale*norm*2/sqrt(3)*mean*np.sqrt(q*p/(B+p))
    axial = scale*norm*mean/sqrt(40*R)
    return dict(grid=count, frequency_bounds=parts.tolist(), finite_correction=float(correction),
                earliest_s=first, gates_us=GATES_US, axial_upper_m=axial.tolist(),
                tangent_upper_m=tangent.tolist(), delta2=delta2.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=10000)
    parser.add_argument("--radius-um", type=float, default=10.)
    parser.add_argument("--y-mm", type=float, default=10.)
    parser.add_argument("--z-mm", type=float, default=1.)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
