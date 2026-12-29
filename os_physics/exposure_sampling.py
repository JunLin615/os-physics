"""Frequency diagnostics for a linearly interpolated exposure record."""
import numpy as np


def audit(times_s, window_s, frequencies_Hz):
    """Worst absolute mean error per unit real sinusoid over unknown phase.

    Compare complex interpolation of samples against a continuous boxcar.
    Include both original samples bracketing a partial segment.
    """
    t, window, f = (np.asarray(a, float) for a in (times_s, window_s, frequencies_Hz))
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0)
            or window.shape != (2,) or not t[0] <= window[0] < window[1] <= t[-1]
            or f.ndim != 1 or not len(f) or not np.isfinite(f).all() or np.any(f < 0)):
        raise ValueError("need increasing times, covered window and finite nonnegative frequencies")
    start, end = window
    knots = np.r_[start, t[(t > start) & (t < end)], end]
    width = end-start
    fraction = np.diff(knots)/width
    rows = []
    for freq in f:
        # Phase origin at the window center.
        z = np.exp(2j*np.pi*freq*((t-start)-width/2))
        y = np.interp(knots, t, z)
        midpoint = (y[1:]+y[:-1])/2
        mean = fraction @ midpoint
        exact = np.sinc(freq*width)
        # With arbitrary phase the real signal is a unit projection of
        # [cos, sin]. The variance error is a symmetric quadratic form.
        def components(values):
            return np.column_stack((values.real, values.imag))

        centered = components(midpoint-mean)
        diff = components(np.diff(y))
        covariance = centered.T @ (fraction[:, None]*centered)
        covariance += diff.T @ (fraction[:, None]*diff)/12.
        twice = np.sinc(2*freq*width)
        truth = np.diag([(1+twice)/2-exact**2, (1-twice)/2])
        rows.append(dict(frequency_Hz=float(freq), continuous_mean_gain=float(exact),
                         sampled_mean_gain=[float(mean.real), float(mean.imag)],
                         worst_mean_error=float(abs(mean-exact)),
                         variance_error_range=np.linalg.eigvalsh(covariance-truth).tolist()))
    return rows
