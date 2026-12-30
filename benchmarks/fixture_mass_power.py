"""Integrate force rate and stored power over an uncertainty band in shoe motion."""
from math import comb

import numpy as np

from .fixture_mass_front import pieces
from .fixture_pressure import _children
from .fixture_transfer import SIZE


def _quadrature():
    # Normalized area weights for products through total degree four.
    q, w = np.polynomial.legendre.leggauss(3)
    u, v = np.meshgrid(.5*(q+1), .5*(q+1))
    b = np.stack((1-u, u*(1-v), u*v), axis=-1).reshape(9, 3)
    return (b[:, :, None]*b[:, None, :]).reshape(9, 9).T, (.5*u*np.outer(w, w)).ravel()


_RULE, _WEIGHT = _quadrature()


def _closed(lo, hi, slow, fast):
    """Exact means on fully closed triangles. Bound pressure uncertainty in power."""
    def values(field):
        return field.reshape(-1, 9) @ _RULE
    a, b = values(lo), values(hi)
    pv = []
    for sign, speed in ((-1, slow), (1, fast)):
        # Positive penetration multiplies speed monotonically. Its uncertainty
        # sees either sign of speed. Bound that part using spatial controls.
        peak = abs(speed).max(axis=(1, 2))[:, None]
        pv.append(.5*((a+b)*values(speed)+sign*(b-a)*peak))
    return np.array([[a, b], [.5*a*a, .5*b*b], [values(slow), values(fast)], pv]).sum(axis=2) @ _WEIGHT


def _mixed(lo, hi, slow, fast):
    """Enclose unresolved cuts and do not assume a sign of normal velocity."""
    def mean(field):
        i, j = np.triu_indices(3)
        return field[:, i, j].mean(axis=1)
    lower = np.maximum(0., mean(lo))
    upper = mean(np.maximum(0., hi))
    extremes = np.array([np.minimum(0., slow.min(axis=(1, 2))),
                         np.maximum(0., fast.max(axis=(1, 2)))])
    # The right derivative at a face exactly touching may be nonzero.
    possible = pieces(hi, 0)[:, 1]*len(hi)/(SIZE[0]*SIZE[1]/10)
    possible[~hi.any(axis=(1, 2))] = 1.
    return np.array([[lower, upper], [.5*lower**2, .5*mean(np.maximum(0., hi)**2)],
                     extremes*possible, extremes*upper]).sum(axis=2)


def integrate(position, velocity, depth):
    """Rows are compression, energy, compression rate and stored power."""
    fields = np.concatenate((position, velocity))
    scale = 1.e12*SIZE[0]*SIZE[1]/(10*fields.shape[1])
    children = _children()
    total = np.zeros((4, 2))
    for level in range(depth+1):
        low, high = fields[:2]
        inside = (low.min(axis=(1, 2)) >= 0.) & (low.max(axis=(1, 2)) > 0.)
        if inside.any():
            total += scale*_closed(*fields[:, inside])
        mixed = (~inside) & (high.max(axis=(1, 2)) >= 0.)
        if not mixed.any():
            break
        fields = fields[:, mixed]
        if level == depth:
            total += scale*_mixed(*fields)
            break
        fields = (children @ fields[:, :, None] @ children.transpose(0, 2, 1)).reshape(4, -1, 3, 3)
        scale *= .25
    return total


def _edge(basis, blocks, motion, error, fraction):
    """Use the displacement polynomial alone at a gate edge."""
    n = motion.shape[1]-1
    t = np.clip(fraction, 0., 1.)
    weights = [comb(n, i)*t**i*(1-t)**(n-i) for i in range(n+1)]
    center = blocks+(basis @ (motion @ weights)).reshape(-1, 3, 3)
    return center+np.array([-1., 1.])[:, None, None, None]*error[None, :, None, None]


def endpoint(basis, blocks, motion, error, fraction, depth):
    displacement = _edge(basis, blocks, motion, error, fraction)
    return integrate(displacement, np.zeros_like(displacement), depth)[:2]


def paired(position, change, depth):
    """Force and energy increments by integration along a displacement path."""
    # At each physical instant let s run from zero to one between paths.
    # d/ds of penetration is the displacement increment, with its own
    # error radius. Enclose the swept positions before integrating.
    swept = np.stack([position[0]+np.minimum(change[0], 0.),
                      position[1]+np.maximum(change[1], 0.)])
    return integrate(swept, change, depth)[2:]


def paired_edge(basis, blocks, motion, change, error, increment_error, fraction, depth):
    position = _edge(basis, blocks, motion, error, fraction)
    delta = _edge(basis, 0., change, increment_error, fraction)
    return paired(position, delta, depth)
