"""Continuous loading boxes for the two fixed primary thermometer branches."""
import json
import numpy as np

from .auxiliary_probe import reference
from os_physics.probe_coverage import predict, evaluate


def centers(n, capacity, contact):
    """Vectorized exact-time symmetric thermal modes at each cell center."""
    a, k = np.meshgrid(2.9 + .2*(np.arange(n)+.5)/n,
                       .116 + .008*(np.arange(n)+.5)/n)
    a, k = a.ravel(), k.ravel()
    inv = np.ones((n*n, 3))/np.sqrt([2., capacity, 1.])
    inv[:, 2] = 1/np.sqrt(a)
    stiffness = np.zeros((n*n, 3, 3))
    stiffness[:, 0, 0] = contact+k
    stiffness[:, 0, 1] = stiffness[:, 1, 0] = -contact
    stiffness[:, 1, 1] = contact+.01
    stiffness[:, 0, 2] = stiffness[:, 2, 0] = -k
    stiffness[:, 2, 2] = k
    rates, modes = np.linalg.eigh(inv[:, :, None]*stiffness*inv[:, None, :])
    weights = 2.6*inv[:, :1]*modes[:, 0, :]*(-np.expm1(-10*rates))/rates
    coast = np.array([0., 4., 10.])
    result = 300 + np.einsum('bim,bm,btm->bti', inv[:, 1:, None]*modes[:, 1:, :],
                             weights, np.exp(-rates[:, None, :]*coast[None, :, None]))
    return result


def bound(n):
    """Uniform per-channel errors for all exact solutions in each cell."""
    # |k/a-k0/a0| <= |k-k0|/amin + kmax |a-a0|/amin²
    d = max(.004/2, .004/2.9 + .124*.1/2.9**2)/n
    t = np.array([10., 14., 20.])
    return d*1.3*(t*t-(t-10)**2)/2


def study(n, runs=256, seed=1578):
    rng = np.random.default_rng(seed)
    sigma = .02
    y = reference(2.95, .118) + np.array([[.25], [-.10]]) + sigma*rng.normal(size=(runs, 2, 2))
    z = np.diff(reference(2.95, .118, coast=10.)[-1]).item()
    measured = z + sigma*np.diff(rng.normal(size=(runs, 2)), axis=1).ravel()
    eps = bound(n)
    accepted = []
    hits = []
    for c, g in ((.4, .2), (.1, .05)):
        values = centers(n, c, g)
        means = np.diff(values[:, 2], axis=1).ravel()
        mask, covered = [], []
        for start in range(0, runs, 32):
            rows = slice(start, start+32)
            result = predict(y[rows], values[:, :2], means, sigma,
                             training_error_K=eps[:2], future_error_K=2*eps[2])
            mask.extend(result["retained"].any(axis=1))
            covered.extend(evaluate(result, measured[rows])["covered"])
        accepted.append(mask)
        hits.append(covered)
    return dict(n=n, runs=runs, seed=seed, channel_bound_K=eps.tolist(),
                possible_per_branch=np.sum(accepted, axis=1).tolist(),
                empty=int((~np.any(accepted, axis=0)).sum()),
                covered=int(np.any(hits, axis=0).sum()))


if __name__ == "__main__":
    for n in (1, 2, 4, 8, 16, 32, 64):
        print(json.dumps(study(n)))
