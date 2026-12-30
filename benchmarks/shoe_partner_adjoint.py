"""Map heat allocation uncertainty to terminal temperatures at fixed bin totals."""
import json

import numpy as np
from scipy.linalg import expm

from .shoe_partner_temperature import clipped, crossing, layout, sources


def support(coeff, radius):
    """Box support with an exact zero-sum constraint, via a weighted median."""
    v = np.asarray(coeff)
    r = np.asarray(radius)
    if (v.ndim != 1 or r.shape != v.shape or not v.size or not np.isfinite([v, r]).all()
            or np.any(r < 0.)):
        raise ValueError("finite sensitivity row and matching nonnegative radii required")
    k = np.argsort(v)
    c = np.cumsum(r[k])
    median = v[k[np.searchsorted(c, .5*c[-1])]]
    return float(abs(v-median) @ r)


def terminal(rows, bins=8, order=4, share=.5, projected=False, exchange_weights=None):
    """Reverse propagation with prescribed motion and binned power."""
    if type(bins) is not int or bins < 1 or len(rows) < 2:
        raise ValueError("positive bin count and at least one leg required")
    x, y, C, K, ids = layout(rows)
    n = len(C)
    transfer = np.eye(n)
    weights = np.empty((0, len(x))) if exchange_weights is None else np.asarray(exchange_weights)
    if weights.ndim != 2 or weights.shape[1] != len(x) or not np.isfinite(weights).all():
        raise ValueError("finite exchange weights with one column per shoe node required")
    future = np.zeros((len(weights), n))
    flow, flow_radius = np.zeros((2, len(weights)))
    storage_radius = 0.
    base, delta, bound, independent = np.zeros((4, n))
    for j in range(len(rows), 1, -1):
        r = sources(rows[:j], share, bins=bins, projected=projected)
        for k in reversed(range(bins)):
            Q = np.r_[r["shoe_bins_J"][k], r["platen_bins_J"][k]]
            offset = np.subtract(r["moving_platen_bins_J"][k], r["platen_bins_J"][k])
            radial = r["moving_radius_J"][k]
            H = np.zeros_like(K)
            H[np.ix_(ids, ids)] += .01*clipped(rows[:j], order, interval=(k/bins, (k+1)/bins))
            # Accumulate weighted outgoing exchange during this bin.
            # Future bins depend on this bin through its end state.
            A = np.zeros((2*n+len(weights),)*2)
            A[2*n:, :n] = (.001/bins)*weights @ H[:len(x)]
            A[:n, :n] = -(.001/bins)*(K+H)/C[:, None]
            A[:n, n:2*n] = np.diag(1/C)
            E = expm(A)
            if len(weights):
                D = future @ E[:n, n+ids]+E[2*n:, n+ids]
                flow += D @ Q+D[:, -len(y):] @ offset
                flow_radius += [support(row, radial) for row in D[:, -len(y):]]
                future = future @ E[:n, :n]+E[2*n:, :n]
            gain = transfer @ E[:n, n+ids]
            base += gain @ Q
            g = gain[:, -len(y):]
            delta += g @ offset
            independent += abs(g) @ radial
            bound += [support(row, radial) for row in g]
            # Combine sensitivities before taking a bound. Each bin
            # supplies the same allocation to all shoe temperatures.
            storage_radius += support(C[:len(x)] @ g[:len(x)], radial)
            transfer = transfer @ E[:n, :n]
    return dict(bins=bins, order=order, share=share, projected=projected, shoe_nodes=len(x),
                base_K=base.tolist(), centre_change_K=delta.tolist(), radius_K=bound.tolist(),
                independent_radius_K=independent.tolist(), shoe_storage_radius_J=storage_radius,
                weighted_exchange_J=flow.tolist(), exchange_radius_J=flow_radius.tolist(),
                excluded_nodes=np.flatnonzero(abs(delta)>bound).tolist())


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", nargs="+", type=int, default=[8, 64])
    parser.add_argument("--projected", action="store_true")
    args = parser.parse_args()
    data = crossing(0, reentry="carried")
    for n in args.bins:
        print(json.dumps(terminal(data, n, projected=args.projected), allow_nan=False), flush=True)
