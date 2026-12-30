"""Boundary-only integral check for the symmetric compressive branch."""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfc

from .shoe_axial import LENGTH, CAPACITY, AREA, SLOPE, EXPANSION, onset


def kernels(t, images):
    """Zeroth and first age moments of face temperature per unit boundary flux."""
    t = np.asarray(t, float)
    if np.any(t < 0) or not np.isfinite(t).all() or type(images) is not int or images < 0:
        raise ValueError("check ages and image count")
    root = np.sqrt(t)
    zero, first = 2*root, 2*t*root/3
    for n in range(1, images+1):
        b = (n*LENGTH)**2/1e-5
        z = np.divide(math.sqrt(b), root, out=np.full_like(t, np.inf), where=root > 0.)
        term = root*np.exp(-z*z)
        integral = 2*(term-math.sqrt(math.pi*b)*erfc(z))
        zero += 2*integral
        first += (4/3)*(t*term-b*integral)
    scale = 1/math.sqrt(math.pi*10*CAPACITY)
    return scale*zero, scale*first


def detached(t, bi=8):
    """Analytic continuation of the original fixed-conductance heating."""
    mean = np.full_like(t, 320., dtype=float)
    face = mean.copy()
    for i in range(12):
        a = i*math.pi
        root = brentq(lambda x: (a+x)*math.sin(x)-bi*math.cos(x), 0., math.pi/2)
        mu = a+root
        amplitude = 40*math.sin(mu)/(mu+math.sin(mu)*math.cos(mu))
        value = amplitude*np.exp(-1e-5*t*(mu/LENGTH)**2)
        mean -= value*math.sin(mu)/mu
        face -= value*math.cos(mu)
    return mean, face


def integrate(steps=256, end=6., images=2, pressure_heat=True, reversible=True):
    start = onset(12)["onset_s"][0]
    if type(steps) is not int or steps < 1 or not start < end <= 10:
        raise ValueError("positive step count and final time between onset and 10 s required")
    dt = (end-start)/steps
    t = np.arange(steps+1)*dt
    mean, face = detached(t+start)
    m, f = kernels(t, images)
    old = (np.diff(f)-t[:-1]*np.diff(m))/dt
    new = np.diff(m)-old
    weights = np.r_[new[0], new[1:]+old[:-1]]
    # w is the transformed heat flux minus the detached flux, w(0)=0.
    w = np.zeros(steps+1)
    gamma = EXPANSION/CAPACITY if reversible else 0.
    past = pressure = 0.
    scale = dt/(2*CAPACITY*LENGTH)
    for j in range(1, steps+1):
        background = 4000*(320-face[j])
        base_face = face[j]+weights[1:j]@w[j-1:0:-1]
        base_mean = mean[j]+past+scale*w[j-1]

        def trial(p):
            factor = math.exp(-gamma*p)
            change = ((305+p/SLOPE)*factor-base_mean)/scale
            conductance = 4000+(.01*p if pressure_heat else 0.)
            surface = base_face+weights[0]*change
            return change+background-conductance*(320*factor-surface), change, surface/factor

        pressure = brentq(lambda p: trial(p)[0], pressure, 15*SLOPE)
        _, w[j], surface = trial(pressure)
        past += scale*(w[j-1]+w[j])
    return dict(steps=steps, time_s=end, images=images, pressure_heat=pressure_heat,
                reversible=reversible, force_N=pressure*AREA, face_K=surface,
                mean_K=305+pressure/SLOPE, max_flux_difference_W_m2=float(max(abs(w))))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, default=256)
    p.add_argument("--end", type=float, default=6.)
    p.add_argument("--images", type=int, default=2)
    p.add_argument("--no-feedback", action="store_false", dest="pressure_heat")
    p.add_argument("--no-work", action="store_false", dest="reversible")
    print(json.dumps(integrate(**vars(p.parse_args())), allow_nan=False))
