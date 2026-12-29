"""What happens when the displacement reference is miscalibrated?"""
import json

import numpy as np
from scipy.optimize import least_squares

from .pad_drift import CHECK, NAMES, POINT, SCALE, layouts, readings, tetra


def profile(runs, measured, gain, datum_nm, starts):
    """Condition on gain and datum, fit seven parameters to force and motion."""
    measured = np.asarray(measured, float)
    if (measured.shape != (len(runs), 2) or not runs or not starts or
            not np.isfinite(measured).all() or not np.isfinite([gain, datum_nm]).all()
            or not .9 <= gain <= 1.1):
        raise ValueError("need finite paired readings, gain in [0.9,1.1], datum and starts")
    if any(not np.isfinite(r).all() or abs(r[0]) > 20 or abs(r[2]) > 1 for r in runs):
        raise ValueError("finite runs within 20 K and valid direction cosines required")

    def unpack(z):
        return np.r_[z*SCALE[:7], datum_nm, gain]

    def residual(z):
        p = unpack(z)
        predicted = np.array([readings(p, run)[1::2] for run in runs])
        return (predicted-measured).ravel()

    bounds = np.array([[-3., .1, 40., -1., 5., -500., -20.],
                       [3., 1., 100., 1., 35., 500., 20.]])/SCALE[:7]
    attempts = []
    for start in starts:
        fit = least_squares(residual, np.array(start)/SCALE[:7], jac="cs",
                            bounds=bounds, max_nfev=500, gtol=1e-11, xtol=1e-12, ftol=1e-12)
        p = unpack(fit.x)
        rank = int(np.linalg.matrix_rank(fit.jac))
        active = [name for name, flag in zip(NAMES, fit.active_mask) if flag]
        row = dict(candidate=dict(zip(NAMES, p.tolist())), chi_square=float(fit.fun@fit.fun),
                   rank=rank, active=active, termination=fit.message, evaluations=fit.nfev)
        if fit.success and rank==7 and not active:
            row.update(status="interior", check_N=float(readings(p, CHECK)[0]))
        else:
            row.update(status="unresolved")
        attempts.append(row)
    return attempts


def study():
    starts = [[0., .4, 60., 0., 18., 0., 0.], [-1., .7, 80., -.3, 22., 30., 1.]]
    truth = tetra(POINT, CHECK)[0]
    for name, runs in layouts().items():
        observed = [tetra(POINT, run)[1::2] for run in runs]
        for datum in (0., 12., 24.):
            attempts = profile(runs, observed, POINT[8], datum, starts)
            for row in attempts:
                if "check_N" in row:
                    row["error_N"] = row["check_N"]-truth
            yield dict(layout=name, datum_nm=datum, check_N=truth, attempts=attempts)


if __name__ == "__main__":
    for result in study():
        print(json.dumps(result, allow_nan=False))
