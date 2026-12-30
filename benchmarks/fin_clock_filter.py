"""Check the full polynomial residual of an affine harmonic clock filter."""
from fractions import Fraction as Q

import numpy as np

from benchmarks.fin_clock_lp import _round


def _value(z):
    return Q(z.real), Q(z.imag)


def _norm(z):
    return abs(z[0])+abs(z[1])


def _series(phase, angle, degree):
    """Rational coefficients of phase * exp(i angle x) and uniform tail."""
    x, y = phase
    terms = [(x, y)]
    tail = _norm(phase)
    for j in range(1, degree+1):
        x, y = -y*angle/j, x*angle/j
        tail *= abs(angle)/j
        if j < degree:
            terms.append((x, y))
    return terms, tail


def _advance(terms):
    """Round a phase proposal and charge both component defects."""
    end = [sum(v) for v in zip(*terms)]
    rounded = tuple(Q(round(x*2**100), 2**100) for x in end)
    return rounded, sum(abs(x-y) for x, y in zip(end, rounded))


def audit(frequency, edges, gain, tau, pieces):
    """State error on exact equal substeps, from the periodic left state."""
    if len(edges) != len(pieces)+1 or len(gain) != len(tau) or len(gain)+1 != len(pieces):
        raise ValueError("use one piece per interval with constant end extensions")
    if frequency < 0 or min(tau) <= 0 or min(gain) < 0:
        raise ValueError("invalid affine filter inputs")
    edges = list(map(Q, edges))
    g, u = (list(map(Q, np.pad(x, 1, mode="edge"))) for x in (gain, tau))
    omega = Q(float(2*np.pi*frequency))
    low = Q("3.1415926535897932384626433832795028841971")
    dw = max(abs(omega-2*p*Q(frequency)) for p in (low, low+Q(1, 10**40)))
    cycles = Q(frequency)*edges[0]
    cycles -= round(cycles)
    seed, tail = _series((Q(1), Q()), 2*low*cycles, 64)
    phase, charge = _advance(seed)
    phase_error = tail+charge+2*abs(cycles)*Q(1, 10**40)
    a, b = _value(pieces[0].coef[0, 0])
    # |1+i omega tau| >= 1 for the true angular frequency.
    initial = (abs(a-omega*u[0]*b-g[0]*phase[0])+abs(b+omega*u[0]*a-g[0]*phase[1])
               +g[0]*phase_error+dw*u[0]*(abs(a)+abs(b)))
    previous = None
    jumps = residual = Q()
    for k, piece in enumerate(pieces):
        degree, count = piece.coef.shape
        degree -= 1
        dt = (edges[k+1]-edges[k])/count
        if dt <= 0 or degree <= 0:
            raise ValueError("use ordered edges and positive polynomial degree")
        dg, du = (g[k+1]-g[k])/count, (u[k+1]-u[k])/count
        for j, row in enumerate(piece.coef.T):
            y = list(map(_value, row))
            if previous is not None:
                jumps += sum(abs(x-z) for x, z in zip(y[0], previous))
            previous = [sum(part) for part in zip(*y)]
            terms, tail = _series(phase, omega*dt, degree)
            local = max(g[k], g[k+1])*(phase_error+tail+dw*dt)
            # Reassemble every coefficient, including the lower powers
            # cancelled in exact arithmetic by the Taylor recurrence.
            for i, value in enumerate(y):
                for part in (0, 1):
                    defect = (1+i*du/dt)*value[part]
                    if i < degree:
                        defect += (u[k]+j*du)*(i+1)/dt*y[i+1][part]-(g[k]+j*dg)*terms[i][part]
                    if i:
                        defect -= dg*terms[i-1][part]
                    local += abs(defect)
            residual = max(residual, local)
            phase, charge = _advance(terms)
            phase_error += tail+dw*dt+charge
    # Relaxation propagates max(initial, residual), and cannot amplify
    # any additive jump between consecutive polynomial pieces.
    return dict(initial=_round(initial, 1), jumps=_round(jumps, 1),
                residual=_round(residual, 1), state=_round(max(initial, residual)+jumps, 1))


if __name__ == "__main__":
    import json
    from pathlib import Path

    from benchmarks.fin_clock_residual import integrate
    from benchmarks.fin_joint_clock import channel

    model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
    for i, run in enumerate(model["runs"]):
        f = run["frequency_Hz"]
        windows, knots, settings = channel(run, i, 1, 0., 0., 0.)
        edges = [min(windows[0][0]-2, knots[0]), *knots, max(windows[-1][1]+2, knots[-1]+1)]
        g, u = np.array(settings).T
        s = 2j*np.pi*f
        start = g[0]*np.exp(s*edges[0])/(1+s*u[0])
        pieces, old = integrate(s, edges, g, u, [start, 0j])
        print(f, sum(p.coef.shape[1] for p in pieces), old, audit(f, edges, g, u, pieces))
