"""Isolate the thermal time step with fixed integrated sources and conductance."""
import json

import numpy as np
from scipy.linalg import expm

from .shoe_partner_temperature import crossing, thermal


def advance(C, K, G, Q, dt, old, steps=None):
    """End and time-mean rises for constant contact and uniform heat rate."""
    n = len(C)
    if steps is None:
        # Augment the temperatures by their normalized integrals and a
        # constant. Avoid inverting the insulated conduction matrix.
        A = np.zeros((2*n+1, 2*n+1))
        A[:n, :n] = -dt*(K+G)/C[:, None]
        A[:n, -1] = Q/C
        A[n:2*n, :n] = np.eye(n)
        z = expm(A) @ np.r_[old, np.zeros(n), 1.]
        return z[:n], z[n:2*n]
    if type(steps) is not int or steps < 1:
        raise ValueError("positive Euler count or None for matrix exponential required")
    T = old
    mean = np.zeros(n)
    for _ in range(steps):
        T = np.linalg.solve(np.diag(C)+(dt/steps)*(K+G), C*T+Q/steps)
        mean += T/steps
    return T, mean


def compare(rows, counts=(1, 2, 4, 8), clip_order=12):
    bank = []
    base = thermal(rows, clip_order=clip_order, capture=bank)
    n = len(base[0]["shoe_K"])
    out = []
    for steps in [None, *counts]:
        old = np.zeros(len(bank[0][0]))
        legs = []
        for C, K, G, Q, dt in bank:
            end, mean = advance(C, K, G, Q, dt, old, steps)
            flow = dt*(G @ mean)
            residual = C*(end-old)+dt*(K @ mean)+flow-Q
            legs.append(dict(shoe_out_J=float(flow[:n].sum()), max_residual_J=float(abs(residual).max()),
                             shoe_K=end[:n].tolist(), platen_K=end[n:].tolist()))
            old = end
        if steps is None:
            reference = old
            outgoing = sum(r["shoe_out_J"] for r in legs)
        out.append(dict(steps=steps, legs=legs, final_max_difference_K=float(abs(old-reference).max()),
                        shoe_out_difference_J=sum(r["shoe_out_J"] for r in legs)-outgoing))
    return out


if __name__ == "__main__":
    print(json.dumps(compare(crossing(0, reentry="carried")), allow_nan=False))
