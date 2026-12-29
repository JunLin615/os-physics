"""Synthetic holdouts straddling an uncertain thermometer zero change."""
import json

import numpy as np

from os_physics.probe_resets import reset_prediction
from .probe_drift import reference


def study(runs=4096, seed=1578):
    truth = np.tile(np.vstack(([300., 300.], reference(.3)[:, 1:])), (2, 1))
    mean = truth[:, 1]-truth[:, 0]
    mask = np.array([False, False, False, True]*2)
    t = np.arange(len(mean))
    cov = .02**2*.8**np.abs(t[:, None]-t)
    rng = np.random.default_rng(seed)
    noise = rng.normal(size=(runs, 2, len(t))) @ np.linalg.cholesky(cov).T
    pairs = truth+noise.transpose(0, 2, 1)
    pairs[..., 1] += np.where(t < 4, .04, -.02)
    held = pairs[:, mask, 1]-pairs[:, mask, 0]
    train = pairs[:, ~mask]
    for correlated in (True, False):
        assumed = 2*cov if correlated else 2*np.diag(np.diag(cov))
        for jump in (0., .08):
            p = reset_prediction(train, mean, assumed, mask, [0, 3, 4, 5],
                                 measured_difference_K=held+[jump, -jump])
            hits = np.column_stack([b["covered"] for b in p["branches"]])
            yield dict(runs=runs, seed=seed, correlated=correlated, jump_K=jump,
                       by_reset=hits.sum(axis=0).tolist(), union=int(p["covered"].sum()),
                       multiple=int((hits.sum(axis=1) > 1).sum()),
                       empty=int((~p["retained"]).sum()))


if __name__ == "__main__":
    print(json.dumps(list(study())))
