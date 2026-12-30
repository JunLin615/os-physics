"""Compare tensor patch readings to an independent mixed-wave trace bound."""
import argparse
import json

import numpy as np
from scipy.special import roots_legendre

from .base_probe_arrival import TAU, TICKS
from .base_probe_arrival_aperture import GATES_US, envelope, tent_envelope
from .base_probe_arrival_mixed import YS, ZS
from .base_probe_arrival_plane import readout
from .base_probe_arrival_volume import operator, propagate, sensors


def average(cells, order, centre, radius, tent=False):
    """Integrate a line interpolant, cutting the patch at all element edges."""
    a, b = centre-radius, centre+radius
    if not 0 <= a < b <= .1:
        raise ValueError("patch must fit the face")
    edges = np.linspace(0., .1, cells+1)
    cuts = np.r_[a, edges[(a < edges) & (edges < b)], b]
    if tent:
        cuts = np.unique(np.r_[cuts, centre])
    points, weights = roots_legendre((order+int(tent))//2+1)
    result = np.zeros(cells*order+1)
    for left, right in zip(cuts, cuts[1:]):
        for p, w in zip(points, weights, strict=True):
            r = (left+right+p*(right-left))/2
            factor = 2*(1-abs(r-centre)/radius) if tent else 1.
            result += factor*w*(right-left)/(2*(b-a))*readout(cells, order, r)
    return result


def narrow(omega, acceleration, gates_us=GATES_US):
    """Direct divided differences on gates after the final change of slope."""
    cut = np.array(TICKS)/10000
    jumps = np.diff(np.diff(acceleration)/10/np.diff(cut), prepend=0.)
    gates = np.array(gates_us)*1e-6
    h = np.diff(gates)
    centre = gates.mean(axis=1, keepdims=True)
    if gates.min() < cut[-2] or gates.max() > cut[-1]:
        raise ValueError("gates must lie in the last drive segment")
    scale = omega*np.sinc(omega*h/(2*np.pi))
    values = np.zeros((len(gates), len(omega)))
    for start, jump in zip(cut[:-1], jumps, strict=True):
        age = centre-start
        decay = np.exp(-(gates[:, :1]-start)/TAU)*np.expm1(-h/TAU)/h
        phase = omega*age
        cosine = (scale*(omega*TAU*np.cos(phase)-np.sin(phase))-decay)/(1+(omega*TAU)**2)
        ramp = age-TAU-TAU**2*decay
        values += jump*(ramp+(decay+cosine)/omega**2)/omega**2
    return values


def study(cells=4, order=4, axial=16, extra=0, radius_um=10., tangent=False):
    r = radius_um*1e-6
    gates = np.array(GATES_US)*1e-6
    first, bound = (tent_envelope if tangent else envelope)(r, gates)
    system = operator(cells, order, axial)
    y = average(cells, order, YS[0]/1000, r, tangent)-average(cells, order, YS[2]/1000, r, tangent)
    z = np.subtract(*[average(cells, order, v/1000, r) for v in ZS])
    area = np.outer(y, z)
    centre = sensors(cells, order)[1]
    readings, error, count = propagate(system, np.array([area, area-centre]), gates.max(),
                                       narrow, extra)
    values, changes = readings.sum(axis=0)[:, :, int(tangent)]
    return dict(axis="y" if tangent else "x", tent_y=tangent, half_width_um=radius_um,
                cells=[axial, cells, cells], order=order, nodes=count,
                gates_us=GATES_US, earliest_s=first, continuum_abs_upper_m=bound.tolist(),
                volume_m=values.tolist(), area_minus_centre_m=changes.tolist(),
                polynomial_error_m=float(error[0]),
                error_floor_m=np.maximum(abs(values)-bound-error[0], 0.).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=4)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--axial", type=int, default=16)
    parser.add_argument("--extra", type=int, default=0)
    parser.add_argument("--radius-um", type=float, default=10.)
    parser.add_argument("--tangent", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
