"""Continuum bead means on arbitrary gates after a left-end power step."""
from math import exp, expm1, pi, sqrt

import numpy as np

from .fin_impedance import _geometry, _impedance, _radius, _uncertainty
from .fin_loaded import _array


def _budget(n):
    """Parabolic inversion of a ramp, per unit time and DC port scale."""
    mu, h = .3*n, 2.5/n
    def alias(y):
        a = 1-y
        return exp(mu*a*a)*sqrt(pi/mu)/(a**3*expm1(2*pi*abs(y)/h))
    omitted = exp(mu*(1-(n*h)**2))/(mu*n*h)
    return (alias(.8)+alias(-1.5)+omitted)/(pi*mu)


def _ramp(age, n, geometry):
    """Time integral of each bead's unit-step response."""
    if age <= 0:
        return np.zeros(len(geometry[4]))
    mu, h = .3*n, 2.5/n
    total = np.zeros(len(geometry[4]))
    for j in range(n+1):
        w = 1+1j*j*h
        q = mu*w*w
        Z = _impedance(q/age, *geometry)[2:, 0]
        total += (1 if j == 0 else 2)*(np.exp(q)*w*Z/(q*q)).real
    return total*(age*mu*h/pi)


def _calibration(geometry, probes, ranges, dc):
    rates = _uncertainty(probes, ranges)
    # Lower relative conductivity bounds perturbed DC self impedances.
    floor = min([1.] + [lo/p[key] for p,r in zip(probes,ranges)
                        for key,(lo,_) in r.items() if key.endswith("_W_K")])
    scale = np.sqrt(dc[0]*dc[2:])*(1+1/floor)
    return geometry, scale, (rates, probes, ranges)


def _change(edges, n, geometry, scale, calibration):
    """Enclose a signed sum of ramps on the same uncertain system."""
    total = np.zeros(len(geometry[4]))
    if not any(any(r.values()) for r in calibration[0]):
        return total
    # Share contour nodes within each factor of two in age.
    h = (8/n**2)**(1/3)
    def tail(t):
        def alias(y):
            a = 1-y
            return exp(t*a*a)*sqrt(pi/t)/(a**3*expm1(2*pi*abs(y)/h))
        return alias(.8)+alias(-1.5)+exp(t*(1-(n*h)**2))/(t*n*h)

    pending = sorted((t,v) for t,v in edges.items() if t>0)
    while pending:
        age = pending[-1][0]
        group = []
        while pending and pending[-1][0] >= age/2:
            t, value = pending.pop()
            group.append((t/age,value))
        error = sum(tail(t)*abs(value) for t,value in group)
        total += age*scale*error/pi
        for j in range(n+1):
            x = j*h
            w = 1+1j*x
            q = w*w
            s = q/age
            z, loss = _impedance(s, *geometry, report=True, tilt=x)
            bound = _radius(s,z,loss,geometry,*calibration,tilt=x)[2:,0]
            weight = sum(np.exp(t*q)*value for t,value in group)
            total += age*h/pi*(1 if j==0 else 2)*abs(weight/w**3)*bound
    return total


def solve(*, length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes,
          times_s, power_W, windows_s, nodes=18, probe_ranges=None):
    """Rectangular powers, ambient before and zero drive outside the history."""
    if type(nodes) is not int or not 1 <= nodes <= 64:
        raise ValueError("choose 1 to 64 contour pairs for binary64")
    geometry = _geometry(length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes)
    times, power = _array(times_s), _array(power_W)
    if not len(power) or len(times) != len(power)+1 or min(np.diff(times)) <= 0:
        raise ValueError("use one power per increasing interval")
    if not probes or not isinstance(windows_s, list) or not windows_s:
        raise ValueError("supply beads and read windows")
    jumps = np.diff(np.r_[0., power, 0.])
    dc = _impedance(0., *geometry).real.diagonal()
    if min(dc) <= 0:
        raise ArithmeticError("could not resolve the DC thermal scale")
    scale = np.sqrt(dc[0]*dc[2:])*_budget(nodes)
    if probe_ranges is not None:
        calibration = _calibration(geometry, probes, probe_ranges, dc)
    cache = {}
    windows = []
    for gate in windows_s:
        left, right = _array(gate)
        if left >= right:
            raise ValueError("use positive window lengths")
        response = np.zeros(len(probes))
        edges = {}
        cost = 0.
        for t, jump in zip(times, jumps):
            if jump == 0 or t >= right:
                continue
            for edge, factor in ((left, -jump), (right, jump)):
                if edge > t:
                    age = edge-t
                    edges[age] = edges.get(age,0.)+factor
                    if age not in cache:
                        cache[age] = _ramp(age, nodes, geometry)
                    response += factor*cache[age]
                    cost += abs(factor)*age
        windows.append(dict(mean_K=(response/(right-left)).tolist(),
                            inversion_bound_K=(cost*scale/(right-left)).tolist()))
        if probe_ranges is not None:
            change = _change(edges,nodes,*calibration)
            windows[-1]["parameter_bound_K"] = (change/(right-left)).tolist()
    return dict(windows=windows, nodes=nodes)
