"""Continuum multiport thermal impedance of a fin with loaded contacts."""
import numpy as np

from .fin_loaded import _array, _positive, _probe


def _geometry(length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes):
    length, k, c, h = map(_positive, (length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K))
    if not isinstance(probes, list):
        raise ValueError("supply a list of probe descriptions")
    ends = np.array([0., length])
    contacts, wires = [], []
    for p in probes:
        contact = dict(p)
        mass = _positive(contact.pop("lead_capacity_J_K", 0.), zero=True)
        side = _positive(contact.pop("lead_side_W_K", 0.), zero=True)
        b = _probe(length, ends, **contact)[-1]
        if b == 0 and (mass or side):
            raise ValueError("distributed lead needs positive axial conductance")
        contacts.append(contact)
        wires.append((b, mass, side))
    edges = np.unique([0., length, *(x for p in probes for x in p["span_m"])])
    dx = np.diff(edges)
    capacities = np.array([p["capacity_J_K"] for p in probes])
    conductance = np.array([_probe(length, edges, **p)[0]*p["contact_W_K"]
                            for p in contacts]).reshape(len(probes), len(dx))
    return k, c, h, dx, capacities, wires, conductance.T


def _wire(s, b, mass, side):
    """Uniform distributed line, far end fixed at ambient."""
    if b == 0 or (mass*s + side) == 0:
        return b
    z = np.sqrt((side+mass*s)/b)
    return b*z/np.tanh(z)


def _impedance(s, k, c, h, dx, capacities, wires, links, *, report=False, tilt=0.):
    """Condense each interval exactly, retaining both endpoints and all beads."""
    leads = np.array([_wire(s, *wire) for wire in wires])
    n = len(dx)+1
    ports = [0, n-1, *range(n, n+len(leads))]
    Y = np.zeros((n+len(leads),)*2, dtype=complex)
    Y[n:, n:] = np.diag(capacities*s + leads + links.sum(axis=0))
    segments = []
    for j, (d, g) in enumerate(zip(dx, links)):
        total = (h+s*c)*d + g.sum()
        z = np.sqrt(total*d/k)
        # Integral of one homogeneous shape function per unit length.
        f = np.tanh(z/2)/z
        # k*z/(d*sinh(z)), avoiding overflow in long thermal spans.
        cross = (k/d)*2*z*np.exp(-z)/(-np.expm1(-2*z))
        both = slice(j, j+2)
        ends = cross*np.array([[1, -1], [-1, 1]]) + total*f*np.eye(2)
        Y[both, both] += ends
        Y[both, n:] -= f*g
        Y[n:, both] -= f*g[:, None]
        feedback = ((1-2*f)/total)*np.outer(g, g)
        Y[n:, n:] -= feedback
        if report:
            segments.append((ends, f*g, np.diag(g)-feedback))
    sources = np.eye(len(Y))[:, ports]
    try:
        fields = np.linalg.solve(Y, sources)
    except np.linalg.LinAlgError as error:
        raise ArithmeticError("unresolved port admittance") from error
    if not report:
        return fields[ports]
    losses = []
    beads = fields[n:]
    for j, (ends, coupling, diagonal) in enumerate(segments):
        temp = fields[j:j+2]
        flux = ends@temp - coupling@beads
        heat = diagonal@beads - np.outer(coupling,temp.sum(axis=0))
        work = (temp.conj()*flux).sum(axis=0)+(beads.conj()*heat).sum(axis=0)
        losses.append(work.real + tilt*work.imag)
    return fields[ports], losses


def _uncertainty(probes, ranges):
    if not isinstance(ranges, list) or len(ranges) != len(probes):
        raise ValueError("supply one range dictionary per probe")
    keys = {"contact_W_K", "capacity_J_K", "lead_W_K", "lead_capacity_J_K", "lead_side_W_K"}
    result = []
    for probe, bounds in zip(probes, ranges):
        if not isinstance(bounds, dict) or set(bounds)-keys:
            raise ValueError("unknown probe uncertainty")
        rates = dict.fromkeys(keys, 0.)
        for key, interval in bounds.items():
            lo, hi = _array(interval)
            nominal = probe.get(key,0.)
            if not 0 < lo <= nominal <= hi:
                raise ValueError("ranges must be positive and contain nominal parameters")
            rates[key] = max(nominal-lo, hi-nominal)/nominal
        result.append(rates)
    return result


def _radius(s, z, losses, geometry, rates, probes, ranges, *, tilt=None):
    """Energy estimate for the first variation and exact resolvent remainder."""
    omega = abs(s)
    capacity, wires = geometry[4:6]
    energy = np.zeros(len(z))
    for link, loss in zip(geometry[-1],losses):
        weight = max((rates[i]["contact_W_K"] for i in np.flatnonzero(link)), default=0.)
        energy += weight*loss
    eta = 0.
    for i, (wire,r) in enumerate(zip(wires, rates)):
        for key, (lo, hi) in ranges[i].items():
            if omega or key not in {"capacity_J_K","lead_capacity_J_K"}:
                eta = max(eta, r[key]*probes[i][key]/lo)
        y = _wire(s, *wire)
        axial = max(r["lead_W_K"],r["lead_side_W_K"])
        if tilt is None:
            line = axial*y.real + r["lead_capacity_J_K"]*y.imag
        else:
            line = max(axial,r["lead_capacity_J_K"])*(y.real+tilt*y.imag)
        factor = line + r["capacity_J_K"]*omega*capacity[i]
        energy += factor*abs(z[2+i])**2
    if np.any(energy < 0):
        raise ArithmeticError("unresolved local energy estimate")
    inverse = np.sqrt(2) if tilt is None else np.hypot(1., tilt)
    return np.sqrt(np.outer(energy, energy))*(1+inverse*eta)


def solve(*, length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes, frequency_Hz, probe_ranges=None):
    """Return real and imaginary impedance matrices, ports left, tip, then beads."""
    geometry = _geometry(length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes)
    freq = _array(frequency_Hz)
    if not len(freq) or min(freq) < 0:
        raise ValueError("supply one or more nonnegative frequencies in Hz")
    if probe_ranges is None:
        Z = np.array([_impedance(2j*np.pi*f, *geometry) for f in freq])
    else:
        rates = _uncertainty(probes, probe_ranges)
        values, radii = [], []
        for f in freq:
            s = 2j*np.pi*f
            z, losses = _impedance(s, *geometry, report=True)
            values.append(z)
            radii.append(_radius(s,z,losses,geometry,rates,probes,probe_ranges).tolist())
        Z = np.array(values)
    result = dict(frequency_Hz=freq.tolist(), real_K_W=Z.real.tolist(), imag_K_W=Z.imag.tolist())
    if probe_ranges is not None:
        result["radius_K_W"] = radii
    return result
