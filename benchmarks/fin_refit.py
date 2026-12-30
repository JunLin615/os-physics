"""Refit only TC1–3 of 50ss1 at aligned spacings and fixed first-order lags."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from .fin_holdout import AREA, C, L, PERIMETER, RHO, X, training


def response(times, params, n, lag_s=0., sites=X[:3]):
    """Unit DC gain lag either on the step input or on every output."""
    if n <= 0 or n % 150 or not np.isfinite(lag_s) or lag_s < 0:
        raise ValueError("require aligned grid and nonnegative finite lag")
    p, h, k = params
    j = np.arange(n+1)
    r = (4*k*(np.sin(j*np.pi/(2*n))*n/L)**2+h*PERIMETER/AREA)/(RHO*C)
    coeff = 2*p/(RHO*C*AREA*L*r)
    coeff[[0, -1]] *= .5
    shapes = coeff[:, None]*np.cos(np.outer(j*np.pi/L, sites))
    t = np.asarray(times)[:, None]
    # Step minus decaying terms. Split the clock to skip modes below exp(-45).
    out = np.empty((len(t), len(sites)))
    if lag_s == 0:
        for start in range(0, len(t), 64):
            block = t[start:start+64]
            m = np.searchsorted(r*block.min(), 45.)
            out[start:start+64] = shapes.sum(axis=0)-np.exp(-block*r[:m])@shapes[:m]
    else:
        # (b exp(-rt) - r exp(-bt))/(b-r) also at coincident rates.
        b = 1/lag_s
        d = np.abs(r-b)
        slow = np.minimum(r, b)
        for start in range(0, len(t), 256):
            block = t[start:start+256]
            dd = np.divide(-np.expm1(-block*d), d, where=d != 0,
                           out=np.broadcast_to(block, (len(block), n+1)).copy())
            out[start:start+256] = (1-np.exp(-block*slow)*(1+slow*dd))@shapes
    out[t[:, 0] == 0] = 0
    return out


def refit(times, data, n, lag_s=0.):
    if data.shape != (len(times), 3):
        raise ValueError("training requires TC1–3")
    def residual(z):
        return (response(times, np.exp(z), n, lag_s)-data).ravel()

    fit = least_squares(residual, np.log([1., 100., 15.]), ftol=1e-11, xtol=1e-11)
    if not fit.success:
        raise RuntimeError(fit.message)
    errors = fit.fun.reshape(-1, 3)
    p, h, k = np.exp(fit.x)
    return dict(cells=n, lag_s=lag_s, power_W=p, h_W_m2K=h, k_W_mK=k,
                rmse_K=np.sqrt((errors**2).mean(axis=0)).tolist(),
                pooled_K=np.sqrt(np.mean(errors**2)),
                log_singular_K=np.linalg.svd(fit.jac, compute_uv=False).tolist())


def fast_limit(times, data, n):
    """Infinite common scaling of P,h,k at fixed P/k,h/k and lag."""
    if data.shape != (len(times), 3):
        raise ValueError("training requires TC1–3")

    def residual(z):
        pk, hk, lag = np.exp(z)
        # Steady recurrence, half-cell endpoints, zero tip flux.
        dx = L/n
        a = 2*np.arcsinh(.5*dx*np.sqrt(hk*PERIMETER/AREA))
        steady = pk*dx/(AREA*np.sinh(a))*(
            np.exp(-a*X[:3]/dx)+np.exp(-a*(2*n-X[:3]/dx)))/(-np.expm1(-2*n*a))
        return (-np.expm1(-times[:, None]/lag)*steady-data).ravel()

    fit = least_squares(residual, np.log([.025, 10., 40.]), ftol=1e-11, xtol=1e-11)
    if not fit.success:
        raise RuntimeError(fit.message)
    pk, hk, lag = np.exp(fit.x)
    return dict(cells=n, fast_limit=True, lag_s=lag, power_over_k_mK=pk,
                h_over_k_per_m=hk, pooled_K=np.sqrt(np.mean(fit.fun**2)),
                rmse_K=np.sqrt(np.mean(fit.fun.reshape(-1, 3)**2, axis=0)).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--cells", type=int, nargs="+", default=[150, 300, 600, 1200])
    parser.add_argument("--lag-s", type=float, nargs="+", default=[0.])
    parser.add_argument("--fast-limit", action="store_true")
    args = parser.parse_args()
    clock, train = training(args.file)
    for count in args.cells:
        if args.fast_limit:
            print(json.dumps(fast_limit(clock, train, count), allow_nan=False), flush=True)
        for lag in args.lag_s:
            print(json.dumps(refit(clock, train, count, lag), allow_nan=False), flush=True)
