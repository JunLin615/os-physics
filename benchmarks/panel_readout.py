"""Small-signal bead lead and first-order readout for the partial-depth panel."""
import numpy as np


def check(wire_J_K, lag_s):
    if not 0 <= lag_s < np.inf or (wire_J_K is not None and not 0 <= wire_J_K < np.inf):
        raise ValueError("use finite nonnegative wire capacity and readout lag")


def admittance(s, wire_J_K):
    """Uniform lead with its remote end clamped to the bath, W/K."""
    if s == 0 or wire_J_K == 0:
        return .01
    z = np.sqrt(s*wire_J_K/.01)
    return .01*z/np.tanh(z)


def discrete(s, wire_J_K, cells):
    """Eliminate interior P1 nodes recursively, starting at the bath."""
    if type(cells) is not int or cells < 1:
        raise ValueError("positive wire cell count required")
    storage = s*wire_J_K/(6*cells)
    diagonal = .01*cells+2*storage
    coupling = -.01*cells+storage
    result = diagonal
    for _ in range(cells-1):
        result = diagonal-coupling**2/(diagonal+result)
    return result
