"""Synthetic shared-offset calibration, finite loading library and holdout."""
import json
from itertools import product

import numpy as np

from os_physics.probe_coverage import evaluate, predict
if __package__:
    from .auxiliary_probe import readings, reference
else:
    from auxiliary_probe import readings, reference


def library(calibrated=False):
    # Frozen before generating noisy data. Include both areas from probe_profile.
    loads = list(product((.80, .82552, .85, 2.9, 3., 3.1),
                         (.042, .04313, .044, .105, .116, .12, .124)))
    if calibrated:
        loads = [(a, k) for a, k in loads if a >= 2.9 and k >= .116]
    pairs = []
    means = []
    for c, g in ((.4, .2), (.1, .05)):
        for a, k in loads:
            pairs.append(readings(c, g, .01, a, k))
            means.append(np.diff(readings(c, g, .01, a, k, coast=10.)[-1]).item())
    return np.array(pairs), np.array(means)


def experiment(models, means, runs=4096, seed=1578, auxiliary=3., link=.12):
    """Independent DOP853 generator, paired random draws across designs."""
    rng = np.random.default_rng(seed)
    sigma = .02
    offsets = np.array([.25, -.10])
    truth = reference(auxiliary, link)
    y = truth + offsets[:, None] + sigma*rng.normal(size=(runs, 2, 2))
    target = np.diff(reference(auxiliary, link, coast=10.)[-1]).item()
    measured = target + sigma*np.diff(rng.normal(size=(runs, 2)), axis=1).ravel()
    errors = rng.normal(size=(runs, 2))
    rows = []
    for noise in (None, .5, .1, .02):
        ref = None if noise is None else offsets + noise*errors
        p = predict(y, models, means, sigma, reference_K=ref, reference_sigma_K=noise)
        hit = evaluate(p, measured)
        accepted = p["retained"].reshape(runs, 2, -1).any(axis=2)
        rows.append(dict(reference_sigma_K=noise, empty=int(hit["empty"].sum()),
                         covered=int(hit["covered"].sum()),
                         retained_per_branch=accepted.sum(axis=0).tolist(),
                         both=int(accepted.all(axis=1).sum()),
                         covered_per_branch=hit["hits"].reshape(runs, 2, -1)
                         .any(axis=2).sum(axis=0).tolist()))
    return dict(runs=runs, seed=seed, sigma_K=sigma, auxiliary_J_K=auxiliary,
                link_W_K=link, true_difference_K=target, rows=rows)


if __name__ == "__main__":
    for restricted in (False, True):
        models, means = library(restricted)
        for link in (.12, .118, .114):
            report = experiment(models, means, link=link)
            print(json.dumps(dict(report, calibrated=restricted), allow_nan=False))
