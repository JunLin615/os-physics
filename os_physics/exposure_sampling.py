"""Frequency diagnostics for a linearly interpolated exposure record."""
from math import fsum

import numpy as np
from scipy.special import spherical_jn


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


def _centered_products(cycles):
    """Mean gains and centered cosine/cosine and sine/sine products."""
    plus = np.sinc(cycles[:, None]+cycles)
    minus = np.sinc(cycles[:, None]-cycles)
    gain = np.sinc(cycles)
    even = (minus+plus)/2-np.outer(gain, gain)
    odd = (minus-plus)/2
    short = cycles < .05
    if short.any():
        # Legendre expansion of exp(i*pi*cycles*x) on [-1,1].
        # Drop the constant mode before taking products. For a short
        # factor the omitted j_13(pi*cycles) is below 1e-23.
        for start, block in ((1, odd), (2, even)):
            n = np.arange(start, 13, 2)[:, None]
            basis = np.sqrt(2*n+1)*spherical_jn(n, np.pi*cycles)
            product = basis[:, short].T @ basis
            block[short] = product
            block[:, short] = product.T
    return gain, even, odd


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
        _, even, odd = _centered_products(np.array([freq*width]))
        truth = np.diag([even[0, 0], odd[0, 0]])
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
    angle = 2*np.pi*(t[:, None]-t[0])*f
    signal = np.cos(angle)*a+np.sin(angle)*b
    y = np.column_stack([np.interp(knots, t, col) for col in signal.T])
    return _moments(c, s, cycles, y, fraction, [(1, t, f, knots, a, b)], t[0])


def _moments(c, s, cycles, y, fraction, channels, epoch):
    # Products of even and odd centered harmonics integrate to zero.
    gain, even, odd = _centered_products(cycles)
    exact = np.outer(c,c)*even + np.outer(s,s)*odd

    midpoint = (y[1:]+y[:-1])/2
    mean = fraction @ midpoint
    deviation = midpoint-mean
    delta = np.diff(y, axis=0)
    sampled = deviation.T @ (fraction[:, None]*deviation)
    sampled += delta.T @ (fraction[:, None]*delta)/12

    # Opposing equal-cycle terms may differ by much less than sqrt(eps).
    # Add amplitudes before forming powers, retaining the original matrix.
    unique, first, groups = np.unique(cycles, return_index=True, return_inverse=True)
    if len(unique) < len(cycles):
        def grouped(values):
            bins = [[] for _ in unique]
            for i, value in zip(groups, values):
                bins[i].append(value)
            return np.array([fsum(items) for items in bins])
        u, v = grouped(c), grouped(s)
        sub = np.ix_(first, first)
        power = fsum((np.outer(u,u)*even[sub]+np.outer(v,v)*odd[sub]).flat)
    else:
        power = fsum(exact.flat)
    # Even unequal frequencies can alias on the sampled grid.
    total = np.array([fsum(row) for row in y])
    mid = (total[1:]+total[:-1])/2
    sampled_power = fraction @ ((mid-fraction @ mid)**2+np.diff(total)**2/12)

    def report(level, variance, cov):
        return dict(mean_m=float(level), variance_m2=float(variance),
                    cross_m2=float(variance-np.trace(cov)), covariance_m2=cov.tolist())

    level, sampled_level = fsum(c*gain), fraction @ mid
    # A small residual can lose every digit in a sum of rounded products.
    # Rebuild phases and both interpolation grids from the input floats.
    if len(c) > 1 and (power < 1e-5*np.trace(exact)
                       or sampled_power < 1e-5*np.trace(sampled)):
        from ._beat import totals
        result = totals(channels, epoch)
        return {name: report(l, v, matrix)
                for name, (l, v), matrix in zip(("continuous", "sampled", "error"),
                                                result, (exact, sampled, sampled-exact))}
    return dict(continuous=report(level, power, exact),
                sampled=report(sampled_level, sampled_power, sampled),
                error=report(sampled_level-level, sampled_power-power, sampled-exact))


def paired(*, reference, sensor, epoch_s=0.):
    """Sensor minus reference at equal fractional progress through each shutter.

    Both tone sets use the same phase epoch. Keep reference terms first,
    with their signs reversed, in the joint covariance matrix.
    """
    if not np.isfinite(float(epoch_s)):
        raise ValueError("finite common phase epoch required")

    channels = []

    def channel(sign, *, times_s, window_s, frequencies_Hz, cosine_m, sine_m):
        t, f, knots, width, _ = _grid(times_s, window_s, frequencies_Hz)
        a, b = np.asarray(cosine_m, float), np.asarray(sine_m, float)
        if a.shape != f.shape or b.shape != f.shape or not np.isfinite([a,b]).all():
            raise ValueError("one finite pair of coefficients per frequency required")
        channels.append((sign, t, f, knots, a, b))
        phase = 2*np.pi*f*((knots[0]-epoch_s)+width/2)
        c = sign*(a*np.cos(phase)+b*np.sin(phase))
        s = sign*(b*np.cos(phase)-a*np.sin(phase))
        angle = 2*np.pi*(t[:, None]-epoch_s)*f
        values = sign*(np.cos(angle)*a+np.sin(angle)*b)
        columns = [np.interp(knots, t, col) for col in values.T]
        return c, s, f*width, (knots-knots[0])/width, columns

    left, right = channel(-1, **reference), channel(1, **sensor)
    grid = np.union1d(left[3], right[3])
    y = np.column_stack([np.interp(grid, axis, col)
                         for _, _, _, axis, columns in (left, right) for col in columns])
    c, s, cycles = [np.concatenate((left[i], right[i])) for i in range(3)]
    return _moments(c, s, cycles, y, np.diff(grid), channels, epoch_s)


def interpolation_budget(*, times_s, window_s, frequencies_Hz, amplitude_bounds_m,
                         residual_acceleration_m_s2=0.):
    """Bound exposure errors for arbitrary tone phases and a C² remainder.

    Each amplitude bounds one real tone. The last argument bounds the
    absolute second derivative of all other motion over bracketing records.
    """
    t, f, knots, _, fraction = _grid(times_s, window_s, frequencies_Hz)
    a = np.asarray(amplitude_bounds_m, float)
    residual = float(residual_acceleration_m_s2)
    if (a.shape != f.shape or not np.isfinite(a).all() or (a < 0).any()
            or not 0 <= residual < np.inf):
        raise ValueError("finite nonnegative tone and residual acceleration bounds required")
    # Linear interpolation error <= M (x-left)(right-x)/2. Integrate
    # this quadratic and its square exactly over each clipped interval.
    index = np.searchsorted(t, knots[:-1], side="right")-1
    left, right = t[index], t[index+1]
    a0, a1 = knots[:-1]-left, right-knots[1:]
    h = np.diff(knots)
    u = np.array([.5-np.sqrt(.15), .5, .5+np.sqrt(.15)])[:, None]
    kernel = (a0+u*h)*(a1+(1-u)*h)/2
    # Cap each tone by twice its amplitude on the entire segment.
    envelope = residual*kernel
    midpoint = np.clip((right-left)/2, a0, a0+h)
    peak = midpoint*((right-left)-midpoint)/2
    peak_error = residual*peak
    for freq, amp in zip(f, a):
        acceleration = amp*(2*np.pi*freq)**2
        use_cap = acceleration*peak > 2*amp
        envelope += np.where(use_cap, 2*amp, acceleration*kernel)
        peak_error += np.minimum(2*amp, acceleration*peak)
    if not np.isfinite(envelope).all() or not np.isfinite(peak_error).all():
        raise ArithmeticError("unresolved interpolation envelope")
    weights = np.array([5,8,5])/18
    mean = weights @ envelope @ fraction
    scale = np.max(envelope)
    rms = scale*np.sqrt(weights @ (envelope/scale)**2 @ fraction) if scale else 0.
    return dict(mean_error_bound_m=float(mean), std_error_bound_m=float(rms),
                peak_error_bound_m=float(peak_error.max()),
                segment_bounds_m=peak_error.tolist(), knots_s=knots.tolist())
