"""Frequency diagnostics for a linearly interpolated exposure record."""
import numpy as np


def _grid(times_s, window_s, frequencies_Hz):
    t, window, f = (np.asarray(a, float) for a in (times_s, window_s, frequencies_Hz))
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0)
            or window.shape != (2,) or not t[0] <= window[0] < window[1] <= t[-1]
            or f.ndim != 1 or not len(f) or not np.isfinite(f).all() or np.any(f < 0)):
        raise ValueError("need increasing times, covered window and finite nonnegative frequencies")
    start, end = window
    knots = np.r_[start, t[(t > start) & (t < end)], end]
    width = end-start
    fraction = np.diff(knots)/width
    return t, f, knots, width, fraction


def audit(times_s, window_s, frequencies_Hz):
    """Worst absolute mean error per unit real sinusoid over unknown phase.

    Compare complex interpolation of samples against a continuous boxcar.
    Include both original samples bracketing a partial segment.
    """
    t, f, knots, width, fraction = _grid(times_s, window_s, frequencies_Hz)
    start = knots[0]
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


def coherent(*, times_s, window_s, frequencies_Hz, cosine_m, sine_m):
    """Compare sampled and continuous displacement for specified coherent tones.

    Real cosine and sine coefficients refer to the first recorded time.
    Matrix entries are covariances between individual tone contributions.
    """
    t, f, knots, width, fraction = _grid(times_s, window_s, frequencies_Hz)
    a, b = np.asarray(cosine_m, float), np.asarray(sine_m, float)
    if a.shape != f.shape or b.shape != f.shape or not np.isfinite([a, b]).all():
        raise ValueError("supply one finite cosine and sine coefficient per frequency")
    phase = 2*np.pi*f*((knots[0]-t[0])+width/2)
    c = a*np.cos(phase)+b*np.sin(phase)
    s = b*np.cos(phase)-a*np.sin(phase)
    cycles = f*width
    # Products of even and odd centered harmonics integrate to zero.
    plus = np.sinc(cycles[:, None]+cycles)
    minus = np.sinc(cycles[:, None]-cycles)
    gain = np.sinc(cycles)
    exact = np.outer(c,c)*((minus+plus)/2-np.outer(gain,gain))
    exact += np.outer(s,s)*(minus-plus)/2

    angle = 2*np.pi*(t[:, None]-t[0])*f
    signal = np.cos(angle)*a+np.sin(angle)*b
    y = np.column_stack([np.interp(knots, t, col) for col in signal.T])
    midpoint = (y[1:]+y[:-1])/2
    mean = fraction @ midpoint
    deviation = midpoint-mean
    delta = np.diff(y, axis=0)
    sampled = deviation.T @ (fraction[:, None]*deviation)
    sampled += delta.T @ (fraction[:, None]*delta)/12

    def report(means, cov):
        return dict(mean_m=float(means.sum()), variance_m2=float(cov.sum()),
                    cross_m2=float(cov.sum()-np.trace(cov)), covariance_m2=cov.tolist())

    return dict(continuous=report(c*gain, exact), sampled=report(mean, sampled),
                error=report(mean-c*gain, sampled-exact))
