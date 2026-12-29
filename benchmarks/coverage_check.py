"""Replay the synthetic full-marker design with independent noisy refits."""
import argparse
import json
import sys

import numpy as np


def check(data, draws=10000, seed=94):
    if type(draws) is not int or draws < 2:
        raise ValueError("use at least two draws")
    jac = np.asarray(data["jacobian_nrad"])
    delta = np.asarray(data["synthetic_change_nrad"])
    marker = data["marker_mm"]
    sigma = data["noise_nrad"]
    level = data["level"]
    rng = np.random.default_rng(seed)
    report = {}
    for name, combo in (("combined", np.ones((1, 2))), ("separate", np.eye(2)), ("three_times", np.eye(6))):
        width = combo.shape[1]
        design = np.vstack((combo @ jac[:width]/sigma, np.eye(5)[:4]/marker))
        mean = np.r_[combo @ delta[:width]/sigma, np.array(data["injected"][:4])/marker]
        records = mean[:, None]+rng.normal(size=(len(mean), draws))
        estimates = np.linalg.lstsq(design, records, rcond=None)[0]
        observations = delta[6:, None]+sigma*rng.normal(size=(2, draws))
        errors = jac[6:] @ estimates-observations
        # Independent normal equations for the well-conditioned all-marker case.
        cov = jac[6:] @ np.linalg.solve(design.T @ design, jac[6:].T)+sigma**2*np.eye(2)
        distances = (errors*np.linalg.solve(cov, errors)).sum(axis=0)
        # Two-dimensional chi-square cutoff has an elementary inverse CDF.
        covered = np.mean(distances <= -2*np.log1p(-level))
        theory = data["cases"][name]["all"]["solution"]["prediction"]["expected_joint_coverage"]
        report[name] = dict(expected=theory, simulated=float(covered),
                            sampling_std=float(np.sqrt(theory*(1-theory)/draws)))
    return dict(seed=seed, draws=draws, cases=report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=94)
    print(json.dumps(check(json.load(sys.stdin), **vars(parser.parse_args())), allow_nan=False))
