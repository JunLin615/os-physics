"""Outward material hull for the synthetic, uniformly loaded probe spans."""
from fractions import Fraction as Q
from itertools import product

import numpy as np

from benchmarks.fin_clock_lp import _round
from benchmarks.fin_clock_space import _sqrt, audited_ports


def _trace(rod, frequency):
    """Upper bounds on squared point and bead norms in K + omega M."""
    k, h, c, length = (Q(rod[key]) for key in
                       ("axial_W_m_K", "side_W_m_K", "capacity_J_m_K", "length_m"))
    loss = h+2*Q("3.14159265358979323846")*Q(frequency)*c
    # coth(x) = 1 + 2/(exp(2x)-1). Lower-bound the denominator with
    # a positive partial sum evaluated at a lower bound for 2x.
    t = 2*length/_sqrt(k/loss)
    term, total = Q(1), Q()
    for j in range(1, 25):
        term *= t/j
        total += term
    point = (1+2/total)*_sqrt(1/(k*loss))
    beads = []
    for p in rod["probes"]:
        a, b = map(Q, p["span_m"])
        beads.append(1/Q(p["contact_W_K"])+min(point, 1/(loss*(b-a))))
    return point, beads


def _relative(z, vertex):
    """Return the rounded relative column and its absolute error in K/W."""
    x, y = Q(z.real), Q(z.imag)
    dx, dy = Q(vertex.real)-x, Q(vertex.imag)-y
    norm2 = x*x+y*y
    if not norm2:
        raise ValueError("material hull requires nonzero nominal ports")
    u = complex((x*dx+y*dy)/norm2, (x*dy-y*dx)/norm2)
    a, b = Q(u.real), Q(u.imag)
    defect = _sqrt((dx-x*a+y*b)**2+(dy-x*b-y*a)**2)
    return u, defect, _sqrt(dx*dx+dy*dy)


def audited_hull(rod, frequency, relative, degree=12, *, tails=None):
    """Return the sharp variance hull with audited space and column errors."""
    from benchmarks.fin_clock_material import FIELDS

    e = Q(relative)
    if not 0 <= e < 1:
        raise ValueError("relative radius must be in [0,1)")
    centre, nominal = audited_ports(rod, frequency, degree)
    point, beads = _trace(rod, frequency)
    scale = (_sqrt(Q(2))/(1-e))**3*e**2
    rest = np.array([_round(_sqrt(point*t)*scale, 1) for t in beads])
    columns = np.empty((len(centre), 8), complex)
    edge = np.zeros(len(centre))
    tail = np.zeros(len(centre))
    if tails is not None:
        from benchmarks.fin_clock_partition import variance
        for low in tails:
            variance(low)
            tails[low] = np.zeros_like(tail)
    for j, signs in enumerate(product((-1, 1), repeat=len(FIELDS))):
        values = {k: Q(rod[k])*(1+s*e) for k, s in zip(FIELDS, signs, strict=True)}
        vertex, radii = audited_ports(dict(rod, **values), frequency, degree) if e else (centre, nominal)
        for i, z in enumerate(centre):
            columns[i, j], defect, gap = _relative(z, vertex[i])
            inv = _sqrt(1/(Q(z.real)**2+Q(z.imag)**2))
            error = Q(radii[i])+defect+Q(rest[i])
            tail[i] = max(tail[i], _round(error*inv, 1))
            if tails is not None:
                for low, bound in tails.items():
                    local = Q(radii[i])+defect+Q(rest[i])*variance(low)
                    bound[i] = max(bound[i], _round(local*inv, 1))
            edge[i] = max(edge[i], _round(gap+Q(radii[i]), 1))
    return centre, nominal, edge, rest, columns, tail
