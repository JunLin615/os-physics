"""Continuum bead means on arbitrary gates after a left-end power step."""
from math import exp, expm1, pi, sqrt

import numpy as np

from .fin_impedance import _rod_box, _floor, _geometry, _impedance, _radius, _uncertainty
from .fin_loaded import _array, _powers


def _budget(n):
    """Parabolic inversion of a ramp, per unit time and DC port scale."""
    mu, h = .3*n, 2.5/n
    def alias(y):
        a = 1-y
        return exp(mu*a*a)*sqrt(pi/mu)/(a**3*expm1(2*pi*abs(y)/h))
    omitted = exp(mu*(1-(n*h)**2))/(mu*n*h)
    return (alias(.8)+alias(-1.5)+omitted)/(pi*mu)


def _ramp(age, n, geometry, port=0):
    """Time integral of each bead's unit-step response."""
    if age <= 0:
        return np.zeros(len(geometry[4]))
    mu, h = .3*n, 2.5/n
    total = np.zeros(len(geometry[4]))
    for j in range(n+1):
        w = 1+1j*j*h
        q = mu*w*w
        Z = _impedance(q/age, *geometry)[2:, port]
        total += (1 if j == 0 else 2)*(np.exp(q)*w*Z/(q*q)).real
    return total*(age*mu*h/pi)


def _calibration(geometry, probes, ranges, dc, port=0, rod_ranges=None):
    rates = _uncertainty(probes, ranges)
    # Lower relative conductivity bounds perturbed DC self impedances.
    box = _rod_box(geometry,rod_ranges)
    floor = min(box[-1],_floor(probes,ranges))
    scale = np.sqrt(dc[port]*dc[2:])*(1+1/floor)
    return geometry, scale, (rates, probes, ranges, box)


def _change(edges, n, geometry, scale, calibration, port=0):
    """Enclose a signed sum of ramps on the same uncertain system."""
    total = np.zeros(len(geometry[4]))
    if not any(calibration[3][:2]) and not any(any(r.values()) for r in calibration[0]):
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
            bound = _radius(s,z,loss,geometry,*calibration,tilt=x)[2:,port]
            weight = sum(np.exp(t*q)*value for t,value in group)
            total += age*h/pi*(1 if j==0 else 2)*abs(weight/w**3)*bound
    return total


def solve(*, length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes,
          times_s, power_W, windows_s, nodes=18, probe_ranges=None, bead_power_W=None,
          rod_ranges=None):
    """Rectangular powers, ambient before and zero drive outside the history."""
    if type(nodes) is not int or not 1 <= nodes <= 64:
        raise ValueError("choose 1 to 64 contour pairs for binary64")
    geometry = _geometry(length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes)
    times, power = _array(times_s), _array(power_W)
    if not len(power) or len(times) != len(power)+1 or min(np.diff(times)) <= 0:
        raise ValueError("use one power per increasing interval")
    if not probes or not isinstance(windows_s, list) or not windows_s:
        raise ValueError("supply beads and read windows")
    if rod_ranges is not None and probe_ranges is None:
        probe_ranges = [{} for _ in probes]
    drives = _powers(bead_power_W,len(probes),len(power))
    sources = [(0,power)]
    if drives is not None:
        sources.extend((j+2,row) for j,row in enumerate(drives) if row.any())
    dc = _impedance(0., *geometry).real.diagonal()
    if min(dc) <= 0:
        raise ArithmeticError("could not resolve the DC thermal scale")
    windows = []
    for gate in windows_s:
        left, right = _array(gate)
        if left >= right:
            raise ValueError("use positive window lengths")
        windows.append(dict(mean_K=np.zeros(len(probes)),inversion_bound_K=np.zeros(len(probes))))
        if probe_ranges is not None:
            windows[-1]["parameter_bound_K"] = np.zeros(len(probes))
    for port,history in sources:
        jumps = np.diff(np.r_[0.,history,0.])
        scale = np.sqrt(dc[port]*dc[2:])*_budget(nodes)
        if probe_ranges is not None:
            calibration = _calibration(geometry, probes, probe_ranges, dc, port, rod_ranges)
        cache = {}
        for gate,row in zip(windows_s,windows):
            left,right = _array(gate)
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
                            cache[age] = _ramp(age,nodes,geometry,port)
                        response += factor*cache[age]
                        cost += abs(factor)*age
            row["mean_K"] += response/(right-left)
            row["inversion_bound_K"] += cost*scale/(right-left)
            if probe_ranges is not None:
                row["parameter_bound_K"] += _change(edges,nodes,*calibration,port)/(right-left)
    return dict(windows=[{k:v.tolist() for k,v in row.items()} for row in windows],nodes=nodes)
