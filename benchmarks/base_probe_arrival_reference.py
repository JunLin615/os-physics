"""Change analytically silent reference strips for the used mixed-pulse contrast."""
import argparse
import json
from math import hypot, sqrt

import numpy as np

from .base_probe_arrival import TAU
from .base_probe_arrival_aperture import GATES_US, envelope, tent_envelope, tent_ratio
from .base_probe_arrival_patch import average, narrow
from .base_probe_arrival_volume import operator, propagate


def bounds(radius, y_ref, z_ref, tangent):
    """Replace y=53 and z=51 mm by centre strips of the specified half-widths."""
    gates = np.array(GATES_US)*1e-6
    first, base = envelope(radius, gates)
    if not (0 < y_ref < .023-radius and 0 < z_ref < .006-radius):
        raise ValueError("reference strips must fit and not overlap the active strip")
    if any(.05-h == .05+h for h in (radius, y_ref, z_ref)):
        raise ValueError("strip too small to represent")
    # Smallest distance to the nearest lateral boundary in either reference.
    dy = min(.047-radius, .05-y_ref)
    dz = min(.049-radius, .05-z_ref)
    next_time = min(hypot(.2, .027-radius, dz),
                    hypot(.2, dy, .044-radius))/sqrt(1920)
    if next_time <= gates.max():
        raise ValueError("another mixed influence may reach a reference")
    ratio = sqrt((1+radius/y_ref)*(1+radius/z_ref))/2
    if not tangent:
        return first, next_time, base, base*ratio
    _, old = tent_envelope(radius, gates)
    # A tent's squared derivative norm scales as inverse half-width cubed.
    dw = sqrt(3*(1-radius/y_ref+(radius/y_ref)**2))/radius
    age = np.maximum(0., gates[:, 1]-first)
    return first, next_time, old, base*ratio*tent_ratio(dw*age/2)


def gate_factor(age, gates, exponent):
    """Twice integrate a causal velocity power then average, retaining the 1/tau cap."""
    a, b = age.T
    result = np.zeros_like(a)
    live = b > 0
    power = exponent+3
    difference = np.ones_like(b)
    both = a > 0
    difference[both] = -np.expm1(power*np.log(a[both]/b[both]))
    result[live] = b[live]**power*difference[live]
    return result/np.diff(gates).ravel()/((power-2)*(power-1)*power*TAU)


def split_bounds(radius, y_ref, z_ref, tangent, *, balanced=False):
    """Form-domain estimate and a localized tangential trace with zero depth integral."""
    first, _, old, centred = bounds(radius, y_ref, z_ref, tangent)
    gates = np.array(GATES_US)*1e-6
    age = np.maximum(gates-first, 0.)
    j = hypot(3250, 2000)
    speed = hypot(sqrt(1920)*3250, sqrt(640)*2000)/j
    scale = sqrt(.002)*j
    ratio = sqrt((1+radius/y_ref)*(1+radius/z_ref))/2
    w = ratio/radius
    if balanced:
        # For each causal cut h append -(2h-t) times the initial jerk
        # on [h,2h]. Its integral cancels the original ramp exactly.
        velocity, power = scale*sqrt(2*speed/(3*.2)), 2.5
        strain = scale*sqrt(8*speed/.2)
    else:
        velocity, power = scale/2, 2.
        strain = 2*scale*sqrt(speed/.4)
    if not tangent:
        estimate = w*sqrt(2*velocity*strain/40)*gate_factor(age, gates, (power+1.5)/2)
        return np.minimum(np.minimum(old, centred), estimate), None
    w *= 2/sqrt(3)
    dw = sqrt(3*(1-radius/y_ref+(radius/y_ref)**2))/radius
    # For each depth rate a>0 the same inequality holds at all ages.
    rates = np.geomspace(10., 1.e7, 241)[:, None]
    bulk = np.sqrt(5*rates/4)*velocity*gate_factor(age, gates, power)
    shear = np.sqrt(1/(4*rates*640)+dw**2/(4*rates**3*1600))
    estimates = w*(bulk+shear*strain*gate_factor(age, gates, 1.5))
    minimum = estimates.min(axis=0)
    return np.minimum(np.minimum(old, centred), minimum), rates[estimates.argmin(axis=0), 0]


def study(cells=4, order=4, axial=32, radius_um=10., y_mm=10., z_mm=1., tangent=False):
    r, ry, rz = radius_um*1e-6, y_mm/1000, z_mm/1000
    first, next_time, old, new = bounds(r, ry, rz, tangent)
    split, rates = split_bounds(r, ry, rz, tangent)
    balanced, _ = split_bounds(r, ry, rz, tangent, balanced=True)
    tightened = np.minimum(split, balanced)
    system = operator(cells, order, axial)
    ys = average(cells, order, .073, r, tangent)
    zs = average(cells, order, .056, r)
    rows = [np.outer(ys-average(cells, order, y, hy, tangent),
                     zs-average(cells, order, z, hz))
            for y, hy, z, hz in ((.053, r, .051, r), (.05, ry, .05, rz))]
    values, error, count = propagate(system, np.array(rows), np.max(GATES_US)*1e-6, narrow, 0)
    readings = values.sum(axis=0)[:, :, int(tangent)]
    limit = np.minimum(old, new)
    return dict(axis="y" if tangent else "x", tent_y=tangent, half_width_um=radius_um,
                reference_half_width_mm=[y_mm, z_mm], first_s=first, reference_s=next_time,
                cells=[axial, cells, cells], order=order, nodes=count, gates_us=GATES_US,
                balanced_upper_m=balanced.tolist(),
                combined_floor_m=np.maximum(abs(readings)-tightened-error[:, None], 0.).tolist(),
                split_upper_m=split.tolist(), depth_rates_m_inv=None if rates is None else rates.tolist(),
                split_floor_m=np.maximum(abs(readings)-split-error[:, None], 0.).tolist(),
                original_upper_m=old.tolist(), centred_upper_m=new.tolist(),
                original_m=readings[0].tolist(), centred_m=readings[1].tolist(),
                first_minus_second_m=(readings[0]-readings[1]).tolist(),
                error_floor_m=np.maximum(abs(readings)-limit-error[:, None], 0.).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=4)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--axial", type=int, default=32)
    parser.add_argument("--radius-um", type=float, default=10.)
    parser.add_argument("--y-mm", type=float, default=10.)
    parser.add_argument("--z-mm", type=float, default=1.)
    parser.add_argument("--tangent", action="store_true")
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
