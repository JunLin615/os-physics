"""Can a wrong reset location conceal a loaded-thermometer model error?"""
import json

import numpy as np

from os_physics.probe_resets import trajectory_prediction
from .auxiliary_probe import readings, reference


def experiment(runs=4096, seed=1578, noisy=True):
    """Three cold readings, one heated, three cold and an independent coast."""
    truth = reference(auxiliary=3.)
    models = np.array([readings(c, g, .01, auxiliary=3.)
                       for c, g in ((.4, .2), (.1, .05))])
    # Tune the true reset jump so that the alternative can absorb its heated
    # discrepancy by moving the reset from just after to just before heating.
    jump = float((truth[0, 1]-truth[0, 0])-(models[1, 0, 1]-models[1, 0, 0]))
    library = np.zeros((2, 8))
    library[:, [3, 7]] = models[..., 1]-models[..., 0]
    pairs = np.full((runs, 8, 2), 300.)
    pairs[:, [3, 7]] = truth
    pairs[:, 4:, 1] += jump
    t = np.arange(8)
    cov = .02**2*.5**np.abs(t[:, None]-t)
    cov[7, :7] = cov[:7, 7] = 0.
    rng = np.random.default_rng(seed)
    noise = rng.normal(size=(runs, 2, 8)) @ np.linalg.cholesky(cov).T
    if noisy:
        pairs += noise.transpose(0, 2, 1)
    return pairs, library, 2*cov, jump


def study(runs=4096, seed=1578):
    pairs, library, cov, jump = experiment(runs, seed)
    for size in (7, 8):
        mask = np.isin(np.arange(size), [1, 3, 5, 7])
        data = pairs[:, :size]
        p = trajectory_prediction(data[:, ~mask], library[:, :size], cov[:size, :size],
                                  mask, [3, 4],
                                  measured_difference_K=data[:, mask, 1]-data[:, mask, 0])
        hits = p["covered_by_candidate"]
        yield dict(runs=runs, seed=seed, reset_jump_K=jump, coast=size == 8,
                   by_reset_candidate=[b["covered"].sum(axis=0).tolist() for b in p["branches"]],
                   both=int(hits.all(axis=1).sum()), neither=int((~p["covered"]).sum()))


if __name__ == "__main__":
    print(json.dumps(list(study())))
