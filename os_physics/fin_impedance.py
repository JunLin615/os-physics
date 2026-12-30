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


def _impedance(s, k, c, h, dx, capacities, wires, links):
    """Condense each interval exactly, retaining both endpoints and all beads."""
    leads = np.array([_wire(s, *wire) for wire in wires])
    n = len(dx)+1
    ports = [0, n-1, *range(n, n+len(leads))]
    Y = np.zeros((n+len(leads),)*2, dtype=complex)
    Y[n:, n:] = np.diag(capacities*s + leads + links.sum(axis=0))
    for j, (d, g) in enumerate(zip(dx, links)):
        total = (h+s*c)*d + g.sum()
        z = np.sqrt(total*d/k)
        # Integral of one homogeneous shape function per unit length.
        f = np.tanh(z/2)/z
        # k*z/(d*sinh(z)), avoiding overflow in long thermal spans.
        cross = (k/d)*2*z*np.exp(-z)/(-np.expm1(-2*z))
        both = slice(j, j+2)
        Y[both, both] += cross*np.array([[1, -1], [-1, 1]]) + total*f*np.eye(2)
        Y[both, n:] -= f*g
        Y[n:, both] -= f*g[:, None]
        Y[n:, n:] -= ((1-2*f)/total)*np.outer(g, g)
    sources = np.eye(len(Y))[:, ports]
    try:
        return np.linalg.solve(Y, sources)[ports]
    except np.linalg.LinAlgError as error:
        raise ArithmeticError("unresolved port admittance") from error


def solve(*, length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes, frequency_Hz):
    """Return real and imaginary impedance matrices, ports left, tip, then beads."""
    geometry = _geometry(length_m, axial_W_m_K, capacity_J_m_K, side_W_m_K, probes)
    freq = _array(frequency_Hz)
    if not len(freq) or min(freq) < 0:
        raise ValueError("supply one or more nonnegative frequencies in Hz")
    Z = np.array([_impedance(2j*np.pi*f, *geometry) for f in freq])
    return dict(frequency_Hz=freq.tolist(), real_K_W=Z.real.tolist(), imag_K_W=Z.imag.tolist())
