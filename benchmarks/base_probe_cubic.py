"""Aperture shift from one signed row of a tensor brick discretization."""
from functools import partial
import json

import numpy as np
from scipy.linalg import eigh

from .base_probe_ritz import forms, product
from .base_probe_signed_space import gate_means
from .base_probe_witness import CASES
from .bow_piecewise import line


def assemble(n, order):
    """Clamp the left cross section after computing uniform drive loads."""
    if type(n) is not int or n < 1:
        raise ValueError("positive transverse cell count required")
    data, loads = [], []
    for i, (cells, length) in enumerate(((2*n, .2), (n, .1), (n, .1))):
        _, w, v, d = line(cells, length, order, order)
        if i == 0:
            v, d = v[:, 1:], d[:, 1:]
        w *= length
        data.append((v, d, w))
        loads.append(w @ v)

    return forms(data, loads)


def weights(n, p, c, width):
    """Physical averages on [0,100] mm, including squares crossing element edges."""
    lo, hi = c-width/2, c+width/2
    if not 0 <= lo <= hi <= 100 or width < 0 or (width and lo == hi):
        raise ValueError("footprint must be on the tip")
    x, w = np.polynomial.legendre.leggauss(p+1)
    V = np.polynomial.legendre.legvander
    coeff = np.linalg.inv(V(np.linspace(-1, 1, p+1), p))
    row = np.zeros(n*p+1)
    for i in range(n):
        a, b = 100*i/n, 100*(i+1)/n
        left, right = max(a, lo), min(b, hi)
        if width == 0 and a <= c <= b:
            row[p*i:p*(i+1)+1] = (V([2*(c-a)/(b-a)-1], p) @ coeff)[0]
            break
        if left < right:
            t = ((right-a)+(left-a)+(right-left)*x)/(b-a)-1
            row[p*i:p*(i+1)+1] += ((right-left)/(hi-lo)/2*w) @ V(t, p) @ coeff
    return row


def tip(n, p, axis, vertex, width):
    x = np.zeros(2*n*p)
    x[-1] = 1
    return np.kron(axis, product(x, *(weights(n, p, c, width) for c in vertex)))


def shift(n, data, probe, *, order):
    measure = partial(tip, n, order, probe["axis"])
    yield from aperture(data, assemble(n, order), measure)


def aperture(data, forms, measure):
    mass, stiffness, load = forms
    square, modes = eigh(stiffness, mass)
    if square[0] <= 0:
        raise ArithmeticError("nonpositive eigenvalue")
    _, a, _, gains, _ = CASES["A"]
    _, b, _, opposite, _ = CASES["B"]
    if not np.array_equal(gains, np.negative(opposite)):
        raise ValueError("opposite drives required")
    row = sum(measure(vertex, 4)-measure(vertex, 0) for vertex in (a, b))
    drive = np.asarray(data["base_m_s2"])*[0., *gains]
    force = -drive @ load.T @ modes
    decay = data["mass_per_s"]+data["stiffness_s"]*square
    yield square, row @ modes, force, decay


if __name__ == "__main__":
    for n in (1, 2):
        for p in (2, 3):
            out = gate_means(n, partial(shift, order=p))
            print(json.dumps(dict(cells=n, order=p, square_minus_point=out),
                             allow_nan=False), flush=True)
