"""Can pulse records and independent fiducials distinguish registration from mesh contrast?"""
import argparse
import json

import numpy as np
from scipy.stats import chi2, ncx2, norm

if __package__:
    from .patch_registration import responses, means
    from .pulse_audit import RATE
else:
    from patch_registration import responses, means
    from pulse_audit import RATE


PARAMETERS = ["length_mm", "width_mm", "x_mm", "y_mm", "mesh_contrast"]


def prediction(center, truth, gain, noise_nrad, level):
    """Gaussian holdout errors with shared fit uncertainty and fixed model discrepancy."""
    model_cov = gain @ gain.T
    pred_cov = model_cov+noise_nrad**2*np.eye(len(center))
    z = norm.isf(.5*(1.-level))
    error = center-truth
    limit = chi2.ppf(level, len(center))
    distance = float(error @ np.linalg.solve(pred_cov, error))

    def bands(cov):
        half = z*np.sqrt(np.diag(cov))
        return np.column_stack((center-half, center+half)).tolist()

    return dict(level=level, predicted_change_nrad=center.tolist(),
                mean_intervals_nrad=bands(model_cov), next_intervals_nrad=bands(pred_cov),
                next_covariance_nrad2=pred_cov.tolist(), joint_threshold=float(limit),
                squared_distance=distance, inside_joint=bool(distance <= limit),
                expected_joint_coverage=float(ncx2.cdf(limit, len(center), distance)))


def fit(jac, delta, holdout, truth, markers, positions, noise_nrad, marker_mm, level=.95):
    """Whiten independent readings and marker constraints before the rank test."""
    rows = np.eye(jac.shape[1])[list(markers)]
    a = np.vstack((jac/noise_nrad, rows/marker_mm))
    b = np.r_[delta/noise_nrad, positions[list(markers)]/marker_mm]
    u, s, vt = np.linalg.svd(a, full_matrices=False)
    rank = int(np.sum(s > s[0]*1.e-10))
    result = dict(rank=rank, singular_values=s.tolist(), solution=None)
    if rank == jac.shape[1]:
        inverse = (vt.T/s) @ u.T
        x = inverse @ b
        result["solution"] = dict(estimate=x.tolist(), std=np.linalg.norm(inverse, axis=1).tolist(),
                                  prediction=prediction(holdout @ x, truth, holdout @ inverse,
                                                        noise_nrad, level),
                                  holdout_error_nrad=(holdout @ x-truth).tolist(),
                                  holdout_fit_std_nrad=np.linalg.norm(holdout @ inverse, axis=1).tolist(),
                                  whitened_residual=float(np.linalg.norm(a @ x-b)))
    return result


def design(noise_nrad=.2, marker_mm=.05, step_mm=.1, modes=24, level=.95):
    if not 0 < level < 1:
        raise ValueError("use a coverage level between zero and one")
    if not (0 < noise_nrad < np.inf and 0 < marker_mm < np.inf and 0 < step_mm <= 1.):
        raise ValueError("use positive finite uncertainties and a 0 to 1 mm positive difference step")
    specs, _, predicted, reference = samples(step_mm, modes)
    nominal = specs[0]
    shifts = specs[-1]-nominal
    base = predicted[0]
    slopes = (predicted[1:5]-predicted[5:9]).T/(2*step_mm)
    jac = np.column_stack((slopes, reference[0]-base))
    delta = reference[-1]-base
    return dict(parameters=PARAMETERS, nominal_mm=nominal.tolist(), injected=[*shifts.tolist(), 1.],
                pulse_order=["translation", "twist"], window_shift_ms=[0., -.4, .35, .55],
                noise_nrad=noise_nrad, marker_mm=marker_mm, step_mm=step_mm, modes=modes,
                jacobian_nrad=jac.tolist(), synthetic_change_nrad=delta.tolist(),
                level=level, cases=compare(jac, delta, nominal, shifts, noise_nrad, marker_mm, level))


def samples(step_mm, modes):
    nominal = np.array([26., 26., 0., 0.])
    shifts = np.array([.3, -.4, .2, .45])
    perturb = step_mm*np.eye(4)
    specs = np.vstack((nominal, nominal+perturb, nominal-perturb, nominal+shifts))
    _, windows, p, q = responses(specs, modes=modes)
    return specs, windows, np.array([readings(mat, windows) for mat in p]), np.array(
        [readings(mat, windows) for mat in (q[0], q[-1])])


# Emit the near-minus-far displacement on a fixed nominal 75 mm
# scale, avoiding use of an unknown x offset in the observation.
def readings(matrix, windows, shifts_ms=(0., -.4, .35, .55)):
    result = []
    for shift_ms in shifts_ms:
        for amplitudes in ((1., 0.), (0., 1.)):
            near, far = means(matrix, windows+shift_ms*.001*RATE, amplitudes)
            result.append((near-far)/.075*1.e9)
    return np.array(result)


def compare(jac, delta, nominal, shifts, noise_nrad, marker_mm, level=.95):
    """Fit the same records using different metrology and pulse schedules."""
    if not (0 < level < 1 and 0 < noise_nrad < np.inf and 0 < marker_mm < np.inf):
        raise ValueError("use positive finite uncertainties and a coverage level in (0,1)")
    cases = {}
    for label, groups in (("combined", [[0, 1]]), ("separate", [[0], [1]]),
                          ("three_times", [[i] for i in range(6)])):
        # A single simultaneous pulse exposure is one measurement.
        train = np.stack([jac[group].sum(axis=0) for group in groups])
        target = np.array([delta[group].sum() for group in groups])
        cases[label] = {}
        for name, markers in (("none", ()), ("center", (2, 3)), ("width", (1,)),
                              ("center_width", (1, 2, 3)), ("dimensions", (0, 1)),
                              ("all", (0, 1, 2, 3))):
            result = fit(train, target, jac[6:], delta[6:], markers, shifts, noise_nrad, marker_mm, level)
            solution = result["solution"]
            if solution:
                length, width, dx, dy = nominal+solution["estimate"][:4]
                solution["inside_face"] = bool(length > 0 and width > 0 and
                    0 <= 105+dx-length/2 and 105+dx+length/2 <= 120 and 75+dx > 0 and
                    0 <= 15+dy-width/2 and 15+dy+width/2 <= 30)
            cases[label][name] = result
    return cases


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--noise-nrad", type=float, default=.2)
    parser.add_argument("--marker-mm", type=float, default=.05)
    parser.add_argument("--step-mm", type=float, default=.1)
    parser.add_argument("--modes", type=int, default=24)
    parser.add_argument("--level", type=float, default=.95)
    print(json.dumps(design(**vars(parser.parse_args())), allow_nan=False))
