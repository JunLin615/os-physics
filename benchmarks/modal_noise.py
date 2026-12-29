"""Compare channel noise under shared and independent instrumentation errors."""
import argparse
import json

import numpy as np
from os_physics.correlate import correlate
if __package__:
    from .modal_array import study
else:
    from modal_array import study


def noisy():
    data = study()
    data["source"] = "Synthetic end fields, independent 0.01 per channel, 0.03 z calibration offset"
    base = data["subspaces"]["edge"]
    names = list(data["channels"])
    common = np.array([0., 1., 1., 1.])
    cov = np.eye(4)*.01**2 + .03**2*np.outer(common, common)
    data["subspaces"] = {
        k: dict(base, channel_noise=dict(channels=names, covariance=matrix.tolist()))
        for k, matrix in [("shared", cov), ("independent", np.diag(cov.diagonal()))]}
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    data = noisy()
    print(json.dumps(data if args.emit else correlate(**data)["subspaces"], allow_nan=False))
