"""Can unknown auxiliary loading and synchronous offsets hide the wrong branch?"""
import json

import numpy as np
from scipy.optimize import least_squares

from .auxiliary_probe import readings, reference


def fit(capacity=.1, contact=.05, drifting=True):
    """Fix the primary branch. Refit the auxiliary on 10 and 14 s only."""
    observed = reference(3.)+np.array([[.25], [-.1]] if drifting else [[.25]])

    def differences(z):
        return observed-readings(capacity, contact, .01, *np.exp(z))

    def offsets(delta):
        return delta.mean(axis=1 if drifting else None, keepdims=True)

    def residual(z):
        d = differences(z)
        return ((d-offsets(d))/.02).ravel()

    target = np.diff(reference(3., coast=10.)[-1]).item()
    rows = []
    for start in ([3., .12], [.5, .04], [6., .3]):
        result = least_squares(residual, np.log(start),
                               bounds=np.log([[.001, .001], [10., 2.]]))
        params = np.exp(result.x)
        singular = np.linalg.svd(result.jac, compute_uv=False)
        resolved = result.success and not result.active_mask.any() and singular[-1] > 1e-6*singular[0]
        row = dict(start=start, auxiliary_J_K=float(params[0]), link_W_K=float(params[1]),
                   offsets_K=offsets(differences(result.x)).ravel().tolist(),
                   chi2=float(2*result.cost), singular_values=singular.tolist(),
                   bounds=result.active_mask.tolist(), status="interior" if resolved else "unresolved")
        if resolved:
            predicted = readings(capacity, contact, .01, *params, coast=10.)
            row["holdout_difference_error_K"] = np.diff(predicted[-1]).item()-target
        rows.append(row)
    return dict(primary_J_K=capacity, primary_W_K=contact, drifting=drifting, starts=rows)


if __name__ == "__main__":
    for branch in ((.4, .2), (.1, .05)):
        for drift in (False, True):
            print(json.dumps(fit(*branch, drift)))
