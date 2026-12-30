"""Independent high-precision check of static modal leakage on fixed projections."""
import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np

from benchmarks.replay_cluster import snapshot
from os_physics.correlate import _channel_noise
from os_physics.project import loads


def reference(cov, train, omitted, digits):
    """Solve the generalized least squares equations in sensor units."""
    with mp.workdps(digits):
        c, a, b = map(mp.matrix, (cov, train, omitted))
        # Solve C X = A, then (X^T A) L = X^T B. No whitening or SVD.
        x = c**-1 * a
        leakage = (x.T*a)**-1 * (x.T*b)
        largest = max(mp.eigsy(leakage*leakage.T, eigvals_only=True))
        return mp.nstr(mp.sqrt(largest), digits)


def stages(record, name, digits=60):
    case = record["case"]
    if case.get("ringdown") is not None:
        raise ValueError("static modal projection only")
    target = case["target"]
    sensors = case["layouts"][name]
    channels = case["channels"]
    raw = np.array([record["projected"][s] for s in sensors], float)
    others = np.setdiff1d(np.arange(raw.shape[1]), target)
    if not len(others):
        raise ValueError("need omitted modes")
    noise = case["noise_m2"]
    ids = [list(channels).index(s) for s in sensors]
    lower, _ = _channel_noise(noise, channels, ids)
    observed = np.linalg.solve(lower, raw)
    u, gains, vt = np.linalg.svd(observed[:, target], full_matrices=False)
    rank = int(np.sum(gains > gains[0]*case["rank_rtol"]))
    row = dict(rank=rank, lower=lower.tolist(), whitened=observed.tolist(),
               singular_values=gains.tolist())
    if rank != len(target):
        return dict(row, status="rank_deficient")
    leakage = (vt.T/gains) @ (u.T @ observed[:, others])
    order = [noise["channels"].index(s) for s in sensors]
    cov = np.array(noise["covariance"])[np.ix_(order, order)]
    gain = float(np.linalg.norm(leakage, ord=2))
    value = reference(cov.tolist(), raw[:, target].tolist(), raw[:, others].tolist(), digits)
    with mp.workdps(digits):
        error = float(mp.mpf(gain)-mp.mpf(value))
    return dict(row, status="resolved", leakage=leakage.tolist(), gain=gain,
                reference=value, difference=error)


def audit(record, digits=60):
    if type(digits) is not int or digits < 20:
        raise ValueError("use at least 20 decimal digits for the reference")
    return {name: stages(record, name, digits) for name in record["case"]["layouts"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--digits", type=int, default=60)
    args = parser.parse_args()
    data = loads(args.project.read_text())
    print(json.dumps(audit(snapshot(data["case"]), args.digits), allow_nan=False))
