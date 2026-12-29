"""Calibrate an affine temperature offset and one response time on a known step."""
import numpy as np
from scipy.optimize import least_squares


def fit(*, source, times_s, readings_K, initial_K, final_K, sigma_K,
        response_bounds_s, holdout=(), rank_rtol=1e-10):
    if not isinstance(source,str) or not source.strip():
        raise ValueError("describe step calibration source")
    t = np.asarray(times_s,float)
    y = np.asarray(readings_K,float)
    bounds = np.asarray(response_bounds_s,float)
    if (t.ndim != 1 or y.shape != t.shape or len(t)<2 or not np.isfinite([t,y]).all()
            or t[0]<0 or np.any(np.diff(t)<=0) or np.any(y<=0)):
        raise ValueError("step calibration needs increasing elapsed times and positive readings")
    if (bounds.shape != (2,) or not np.isfinite(bounds).all() or not 0 < bounds[0] < bounds[1]
            or not np.isfinite([initial_K,final_K,sigma_K]).all()
            or min(initial_K,final_K,sigma_K)<=0 or not 0 < rank_rtol < 1):
        raise ValueError("check bath temperatures, noise, time constant bounds and rank threshold")
    training = np.ones(len(t),bool)
    for i in holdout:
        if type(i) is not int or not 0 <= i < len(t) or not training[i]:
            raise ValueError("holdout indices must be valid and unique")
        training[i] = False
    if training.sum()<2:
        raise ValueError("provide at least two training observations")
    def residual(p):
        return (final_K+(initial_K-final_K)*np.exp(-t/np.exp(p[1]))+p[0]-y)/sigma_K
    def jac(p):
        u = t[training]/np.exp(p[1])
        return np.column_stack((np.ones_like(u),(initial_K-final_K)*u*np.exp(-u)))/sigma_K
    lo,hi = np.log(bounds)
    sol = least_squares(lambda p: residual(p)[training],[0.,.5*(lo+hi)],jac=jac,
                        bounds=([-np.inf,lo],[np.inf,hi]))
    _,s,vh = np.linalg.svd(sol.jac,full_matrices=False)
    if (not sol.success or sol.active_mask.any() or s[-1] <= rank_rtol*s[0]):
        raise ValueError("step calibration unresolved, check bounds and transient sampling")
    bias,lag = float(sol.x[0]),float(np.exp(sol.x[1]))
    factor = np.diag([1.,lag])@vh.T/s
    cov = factor@factor.T
    errors = sigma_K*residual(sol.x)
    return dict(source=source,bias_K=bias,response_s=lag,covariance=cov.tolist(),
                singular_values=s.tolist(),error_K=errors.tolist(),
                chi_square=float(sol.fun@sol.fun),holdout=list(holdout),
                holdout_rmse_K=float(np.sqrt(np.mean(errors[~training]**2))) if holdout else None)
