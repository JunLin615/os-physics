"""Allow arbitrary timing of nonnegative nodal heat inside each prescribed bin."""

import numpy as np
from scipy.linalg import expm


def envelope(C, K, contact, heat, dt, weights):
    """Bounds for weighted shoe exchange at q=0 and q=1, in J.

    Heat stores both sides' full nodal energies, before splitting by q.
    K and each contact block are symmetric positive semidefinite.
    """
    if not np.isfinite(heat).all() or np.min(heat) < 0.:
        raise ValueError("finite nonnegative heat required")
    m = weights.shape[1]
    n = len(C)
    scale = np.sqrt(C)
    future = np.zeros((len(weights), n))
    endpoints = np.zeros((2, len(weights), 2))
    for G, Q in zip(contact[::-1], heat[::-1], strict=True):
        # Capacity-normalized coordinates z=sqrt(C)*T. For an impulse
        # with u of this bin remaining, the exchange response is
        # future exp(-uA) + H integral_0^u exp(-sA) ds, before 1/sqrt(C).
        A = dt*(K+G)/scale[:, None]/scale
        H = dt*weights @ G[:m]/scale
        block = np.zeros((2*n, 2*n))
        block[:n, :n] = -A
        block[n:, :n] = np.eye(n)
        E = expm(block)
        start = future @ E[:n, :n]+H @ E[n:, :n]
        # The secant error is at most sup |response''|/8.
        radius = np.linalg.norm((future @ A-H) @ A, axis=1)[:, None]/8
        lo = (np.minimum(start, future)-radius)/scale
        hi = (np.maximum(start, future)+radius)/scale
        for index, side in enumerate((slice(m, None), slice(m))):
            endpoints[index, :, 0] += lo[:, side] @ Q[side]
            endpoints[index, :, 1] += hi[:, side] @ Q[side]
        future = start
    return endpoints


def balance(C, K, contact, heat, dt, slope):
    """Remove nominal share sensitivity before enclosing local exchanges."""
    m = len(slope)
    weights = np.vstack([np.ones(m), np.eye(m)-slope[:, None]/slope.sum()])
    a, b = envelope(C, K, contact, heat, dt, weights)
    result = dict(endpoint_net_J=[a[0].tolist(), b[0].tolist()],
                  share_bounds=None, node_bounds_J=None)
    if a[0, 1] < 0. < b[0, 0]:
        shares = (-a[0]/(b[0]-a[0]))[::-1]
        ranges = np.array([(1-q)*a[1:]+q*b[1:] for q in shares])
        result.update(share_bounds=shares.tolist(),
                      node_bounds_J=np.column_stack([ranges[:, :, 0].min(axis=0),
                                                     ranges[:, :, 1].max(axis=0)]).tolist())
    return result
