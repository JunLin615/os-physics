"""Rational continuum residual of the floating loaded-fin clock trial."""
from fractions import Fraction as Q
from math import ceil, isqrt

import numpy as np

from benchmarks.fin_galerkin import ports


def _sqrt(x):
    """Dyadic upper bound, including conversion for small residuals."""
    return Q(isqrt((x.numerator << 256)//x.denominator)+1, 1 << 128) if x else Q()


def _poly(v):
    """Endpoint values and integrated Legendre bubbles to Legendre coefficients."""
    p = [(v[0]+v[1])/2, (v[1]-v[0])/2]+[Q()]*(len(v)-2)
    for i in range(2, len(v)):
        p[i] += v[i]/(2*i-1)
        p[i-2] -= v[i]/(2*i-1)
    return p


def _derivative(p):
    return [(2*i+1)*sum(p[i+1::2], Q()) for i in range(len(p))]


def _cells(rod, max_length, wire_cells):
    probes = rod["probes"]
    edges = sorted({0., rod["length_m"]} | {x for p in probes for x in p["span_m"]})
    spans = [tuple(map(Q, p["span_m"])) for p in probes]
    k, h, c = (Q(rod[key]) for key in ("axial_W_m_K", "side_W_m_K", "capacity_J_m_K"))
    left = len(probes)
    for a, b in zip(edges, edges[1:]):
        # Use the trial's count but recover exact endpoints and widths.
        count = ceil((b-a)/max_length)
        density = [Q(p["contact_W_K"])/(v-u) if u <= a and b <= v else Q()
                   for p, (u, v) in zip(probes, spans, strict=True)]
        for _ in range(count):
            yield left, False, (Q(b)-Q(a))/count, k, h+sum(density), c, density
            left = None
    for i, probe in enumerate(probes):
        w = Q(probe.get("lead_W_K", 0))
        if w:
            for j in range(wire_cells):
                yield i if not j else None, j == wire_cells-1, Q(1, wire_cells), w, Q(),                     Q(probe.get("lead_capacity_J_K", 0)), []


def _residual(rod, omega, degree, trial, cells):
    probes = rod["probes"]
    n = len(probes)
    length, k, h = (Q(rod[key]) for key in ("length_m", "axial_W_m_K", "side_W_m_K"))
    point = _sqrt(1/(length*h)+length/k)
    traces = [_sqrt(1/Q(p["contact_W_K"])+1/(h*(Q(p["span_m"][1])-Q(p["span_m"][0]))))
              for p in probes]
    factors = traces+[point]*(len(trial)-n-1)+[Q()]
    jumps = [[Q() for _ in trial] for _ in range(2)]
    jumps[0][n] = -1
    parts = [list(map(Q, x)) for x in (trial.real, trial.imag)]
    for i, probe in enumerate(probes):
        for r, sign in enumerate((-1, 1)):
            jumps[r][i] = (Q(probe["contact_W_K"])*parts[r][i]
                           +sign*omega*Q(probe["capacity_J_K"])*parts[1-r][i])
    rod_sq = wire = Q()
    for j, (start, grounded, dx, axial, loss, mass, density) in enumerate(cells):
        left = start if start is not None else right
        base = n+1+j*degree
        right = len(trial)-1 if grounded else base
        ids = [left, right, *range(base+1, base+degree)]
        polys = [_poly([part[t] for t in ids]) for part in parts]
        squared = Q()
        for r, sign in enumerate((-1, 1)):
            slope = _derivative(polys[r])
            jumps[r][left] -= 2*axial/dx*(sum(slope[::2])-sum(slope[1::2]))
            jumps[r][right] += 2*axial/dx*sum(slope)
            residual = [loss*u+sign*omega*mass*v-4*axial/dx**2*d
                        for u, v, d in zip(polys[r], polys[1-r], _derivative(slope), strict=True)]
            for t, g in enumerate(density):
                jumps[r][t] -= dx*g*polys[r][0]
                residual[0] -= g*parts[r][t]
            squared += dx*sum(v*v/(2*i+1) for i, v in enumerate(residual))
        if density:
            rod_sq += squared
        else:
            if not grounded:
                factors[right] = _sqrt(1/axial)
            wire += _sqrt(dx*squared/axial)
    dual = _sqrt(rod_sq/h)+wire+sum(f*_sqrt(x*x+y*y)
                                   for f, x, y in zip(factors, *jumps, strict=True))
    return [dual*t for t in traces]


def audited_ports(rod, frequency, degree, *, max_length=.005, wire_cells=4):
    # Only the Galerkin proposal uses rounded corner coefficients.
    rounded = dict(rod)
    for key in ("axial_W_m_K", "side_W_m_K", "capacity_J_m_K"):
        rounded[key] = float(rod[key])
    trial = ports(rounded, frequency, degree, max_length=max_length, wire_cells=wire_cells,
                  return_trial=True)
    if trial[-1] or not np.isfinite(trial).all():
        raise ArithmeticError("require finite trial with grounded wire ends")
    cells = list(_cells(rod, max_length, wire_cells))
    # The continuum residual is affine in omega for this fixed trial.
    pi = Q("3.1415926535897932384626433832795028841971")
    radii = [_residual(rod, 2*p*Q(frequency), degree, trial, cells)
             for p in (pi, pi+Q(1, 10**40))]
    upper = np.array([float(max(pair)) for pair in zip(*radii, strict=True)])
    return trial[:len(upper)], np.nextafter(upper, np.inf)


if __name__ == "__main__":
    import json
    from pathlib import Path

    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    rod = model["loaded_cover"]["rod"]
    for run in model["runs"]:
        f = run["frequency_Hz"]
        for degree in (8, 12):
            _, old = ports(rod, f, degree)
            _, bound = audited_ports(rod, f, degree)
            print(f, degree, old, bound)
