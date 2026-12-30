"""Integrate force rate and stored power over an uncertainty band in shoe motion."""
from math import comb

import numpy as np

from os_physics import _stop_integrals
from .fixture_transfer import SIZE


def integrate(position, velocity, depth):
    return _stop_integrals.integrate(position, velocity, depth, 1.e12*SIZE[0]*SIZE[1]/10)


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
