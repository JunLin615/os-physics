"""Harmonic fin and distributed wires with an energy residual (SI units)."""
import numpy as np
from numpy.polynomial import legendre as leg


def ports(rod, frequency, degree, *, max_length=.005, wire_cells=4, return_trial=False):
    """Bead K/W under unit left excitation, and absolute error excluding roundoff.

    Supports positive uniform contact spans, scalar leads to a fixed bath,
    positive side loss and unforced right tip. Dense, for small controls.
    With return_trial, return the assembled trial coefficients instead
    for an independent continuum residual check.
    """
    if (type(degree) is not int or degree < 1 or type(wire_cells) is not int
            or wire_cells < 1 or not np.isfinite(max_length) or max_length <= 0):
        raise ValueError("positive degree, length and wire count required")
    length, k, c, h = [rod[key] for key in
                        ("length_m", "axial_W_m_K", "capacity_J_m_K", "side_W_m_K")]
    if not (np.all(np.isfinite([length, k, c, h, frequency]))
            and min(length, k, c, h) > 0 and frequency >= 0):
        raise ValueError("positive rod constants and nonnegative frequency required")
    s = 2j*np.pi*frequency
    probes = rod["probes"]
    contacts, widths, wires, beads = [], [], [], []
    breaks = {0., length}
    for probe in probes:
        a, b = probe["span_m"]
        g, mass = probe["contact_W_K"], probe["capacity_J_K"]
        w, u = probe.get("lead_W_K", 0.), probe.get("lead_capacity_J_K", 0.)
        if ("lead_sections" in probe or probe.get("lead_side_W_K", 0.)
                or not np.all(np.isfinite([a, b, g, mass, w, u]))
                or not (0 <= a < b <= length and g > 0 and min(mass, w, u) >= 0)
                or (w == 0 and u)):
            raise ValueError("use uniform contacts and scalar leads without side loss")
        contacts.append(g)
        widths.append(b-a)
        breaks.update([a, b])
        wires.append((w, u))
        beads.append(g+s*mass)
    g = np.array(contacts)
    width = np.array(widths)
    points = sorted(breaks)
    lines = []
    for a, b in zip(points, points[1:]):
        links = np.array([p["span_m"][0] <= a and b <= p["span_m"][1] for p in probes])
        count = int(np.ceil((b-a)/max_length))
        lines.extend([((b-a)/count, k, h+s*c, links*g/width)]*count)

    # Local basis on [-1,1], linear endpoints and integrated Legendre bubbles.
    x, weights = leg.leggauss(degree+1)
    shape = np.zeros((degree+1, degree+1))
    shape[:2, :2] = [[.5, .5], [-.5, .5]]
    for j in range(2, degree+1):
        shape[[j-2, j], j] = [-1/(2*j-1), 1/(2*j-1)]
    values = leg.legvander(x, degree)@shape
    derivatives = leg.legvander(x, degree-1)@leg.legder(shape)
    slopes = leg.legvander([-1, 1], degree-1)@leg.legder(shape)
    curvature = leg.legval(x, leg.legder(shape, 2)).T
    stiffness = derivatives.T@(weights[:, None]*derivatives)
    capacity = values.T@(weights[:, None]*values)
    mean = weights@values/2

    # Beads first, then rod and each active lead. Ground shares the last row.
    n = len(beads)
    count = len(lines)+wire_cells*sum(w > 0 for w, u in wires)
    ground = n+1+degree*count
    matrix = np.zeros((ground+1, ground+1), complex)
    matrix[:n, :n] = np.diag(beads)
    elements = []

    def assemble(left, right, row, wire=False):
        dx, axial, loss, density = row
        j = n+1+degree*len(elements)
        ids = np.r_[left, right, j+1:j+degree]
        matrix[np.ix_(ids, ids)] += 2*axial/dx*stiffness+(loss+sum(density))*dx/2*capacity
        link = dx*np.outer(density, mean)
        matrix[:n, ids] -= link
        matrix[ids, :n] -= link.T
        elements.append((ids, dx, axial, loss+sum(density), density, wire))

    left = n
    for j, row in enumerate(lines):
        right = n+1+degree*j
        assemble(left, right, row)
        left = right
    for i, (w, u) in enumerate(wires):
        if w:
            left = i
            for j in range(wire_cells):
                right = ground if j+1 == wire_cells else n+1+degree*len(elements)
                assemble(left, right, (1/wire_cells, w, s*u, np.zeros(n)), True)
                left = right
    # A grounded last endpoint leaves one unused row for each lead.
    free = np.unique(np.concatenate([np.arange(n), *(ids for ids, *_ in elements)]))
    free = free[free != ground]
    power = np.zeros(ground+1)
    power[n] = 1.
    temp = np.zeros_like(power, complex)
    temp[free] = np.linalg.solve(matrix[np.ix_(free, free)], power[free])
    if return_trial:
        return temp
    point = np.sqrt(1/(length*h)+length/k)
    trace = np.sqrt(1/g+1/(width*h))
    factor = np.full(ground+1, point)
    factor[:n] = trace
    factor[ground] = 0.
    jump = -power.astype(complex)
    jump[:n] = np.array(beads)*temp[:n]
    rod_sq = wire_norm = 0.
    for ids, dx, axial, loss, density, wire in elements:
        v = temp[ids]
        jump[ids[:2]] += [-1., 1.]*(2*axial/dx*(slopes@v))
        jump[:n] -= dx*density*(mean@v)
        r = loss*(values@v)-4*axial/dx**2*(curvature@v)-density@temp[:n]
        norm_sq = dx/2*(weights@abs(r)**2)
        if wire:
            if ids[1] != ground:
                factor[ids[1]] = 1/np.sqrt(axial)
            wire_norm += np.sqrt(dx*norm_sq/axial)
        else:
            rod_sq += norm_sq
    dual = np.sqrt(rod_sq/h)+wire_norm+abs(jump)@factor
    return temp[:n], dual*trace
