"""Build bounded time and bath weights for tank_scale deposition fits."""
import numpy as np


def bath_weights(times_s, training_K, holdout_K):
    """Quadratic Bernstein basis at interval centers, linear between extreme baths.

    Columns are cold start, control, end, then the three hot coefficients.
    The middle coefficient controls curvature and is not a midpoint reading.
    """
    t = np.asarray(times_s, float)
    baths = np.asarray(training_K, float)
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all()
            or not np.all(t[1:] > t[:-1]) or not np.isfinite(float(t[-1])-float(t[0]))):
        raise ValueError("provide increasing finite times_s with finite duration")
    if (baths.ndim != 1 or len(baths) < 2 or not np.isfinite(baths).all()
            or baths.min() <= 0 or baths.min() == baths.max()):
        raise ValueError("training_K must span distinct positive finite bath temperatures")
    cold, hot = baths.min(), baths.max()
    if np.ndim(holdout_K) or not cold <= float(holdout_K) <= hot:
        raise ValueError("holdout_K must be within the training bath range")
    x = (t-t[0])/(t[-1]-t[0])
    u = (x[1:]+x[:-1])/2
    time = np.column_stack(((1-u)**2, 2*u*(1-u), u**2))
    b = (np.append(baths, float(holdout_K))-cold)/(hot-cold)
    return np.concatenate([(1-b[:, None, None])*time, b[:, None, None]*time], axis=2).tolist()
