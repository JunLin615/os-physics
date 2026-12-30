"""Compare displacement arrays for a mass-normalized mode cluster."""
from itertools import combinations
from math import comb

import numpy as np
from scipy.linalg import solve_triangular

from . import solve as run_model
from .correlate import _channel_noise, _contrast_root, _label, _project, _vector


def _history(hz, windows_s, damping_ratio):
    """Window averages of ring-down from unit initial position or velocity/omega."""
    times = np.asarray(windows_s, float)
    if (times.ndim != 2 or times.shape[1] != 2 or not len(times)
            or not np.isfinite(times).all() or times.min() < 0
            or np.any(times[:, 0] >= times[:, 1]) or np.any(times[1:, 0] < times[:-1, 1])):
        raise ValueError("windows_s needs ordered nonoverlapping nonnegative intervals")
    if type(damping_ratio) not in (float, int) or not 0 <= damping_ratio < 1:
        raise ValueError("provide a common damping_ratio in [0, 1)")
    beta = np.sqrt(1-damping_ratio**2)
    pole = 2*np.pi*hz*(-damping_ratio+1j*beta)
    start, stop = times[:, :1], times[:, 1:]
    duration = stop-start
    z = pole*duration
    integral = np.exp(pole*start)*np.expm1(z)/z
    if damping_ratio == 0:
        cycles = duration*hz
        integral[(cycles > 0) & (cycles == np.rint(cycles))] = 0.
    velocity = integral.imag/beta
    return np.stack((integral.real+damping_ratio*velocity, velocity), axis=-1)


def _drift_remainder(hz, windows_s, damping_ratio):
    """Window means minus constant and linear Taylor terms for small omega*t."""
    from math import factorial

    # The mean of t^k on [a,b] is sum(a^i b^(k-i))/(k+1).
    # Generate oscillator derivatives in scaled time without dividing by
    # either window width or damped frequency.
    a, b = np.asarray(windows_s, float).T[:, :, None]*(2*np.pi*hz)
    out = np.zeros((*a.shape, 2))
    power, moment = a, a+b
    position, velocity = 0., 1.
    for k in range(2, 14):
        position, velocity = -velocity, position-2*damping_ratio*velocity
        power = power*a
        moment = power+b*moment
        out += (moment/factorial(k+1))[..., None]*[position, velocity]
    return out


def _lag_root(lags):
    """Fraction-free Schur recursion for a symmetric Toeplitz covariance."""
    from mpmath import mp

    ctx = mp.clone()
    ctx.dps = 40
    ratios = [float(x).as_integer_ratio() for x in lags]
    unit = max(d for _, d in ratios)  # binary denominators divide the largest
    forward = backward = [p*(unit//d) for p, d in ratios]
    root = np.zeros((len(lags), len(lags)))
    determinant = 1
    for k in range(len(lags)):
        # For integer-scaled samples, multiply conditional covariances by
        # the leading k-by-k determinant. Forward uses X_k vs X_(k+j)
        # given X_0..X_(k-1). Backward uses X_0 vs X_(k+j) given X_1..X_k.
        pivot = forward[0]  # next leading determinant
        if pivot <= 0:
            raise ValueError("nonpositive window pivot")
        scale = ctx.sqrt(unit*determinant*pivot)
        root[k:, k] = [float(ctx.mpf(x)/scale) for x in forward]
        if not root[k, k]:
            raise ValueError("unresolved window scale")
        if len(forward) == 1:
            break
        # Condition both endpoints on the opposite endpoint after
        # removing X_1..X_k. Bordered determinants ensure exact division.
        cross = backward[1]
        f, b = [], []
        for x, y in zip(forward, backward[1:]):
            f.append((pivot*x-cross*y)//determinant)
            b.append((pivot*y-cross*x)//determinant)
        forward, backward, determinant = f, b, pivot
    return root


def _dense_window_root(corr):
    """Fraction-free symmetric elimination of a nonstationary window block."""
    from mpmath import mp

    ctx = mp.clone()
    ctx.dps = 40
    n = len(corr)
    ratios = [[float(x).as_integer_ratio() for x in row] for row in corr]
    unit = max(d for row in ratios for _, d in row)
    # Retain the exact symmetric average even for near-symmetric input.
    a = [[p*(unit//d) for p, d in row] for row in ratios]
    for i in range(n):
        for j in range(i+1):
            a[i][j] += a[j][i]
    unit *= 2
    root = np.zeros((n, n))
    previous = 1
    for k in range(n):
        pivot = a[k][k]
        if pivot <= 0:
            raise ValueError("nonpositive window pivot")
        scale = ctx.sqrt(unit*previous*pivot)
        for i in range(k, n):
            row = a[i]
            x = row[k]
            root[i, k] = float(ctx.mpf(x)/scale)
            # Each trailing entry is a bordered minor. Sylvester's
            # identity makes division by the previous determinant exact.
            for j in range(k+1, i+1):
                row[j] = (pivot*row[j]-x*a[j][k])//previous
        if not root[k, k]:
            raise ValueError("unresolved window scale")
        previous = pivot
    return root


def _window_resolved(matrix, lower):
    """Cross-check the norm estimator against all inverse columns near dependence."""
    from scipy.linalg import cho_solve
    from scipy.linalg.lapack import dpocon

    norm = np.linalg.norm(matrix, 1)
    limit = np.sqrt(np.finfo(float).eps)
    reciprocal, info = dpocon(lower, norm, uplo="L")
    if info or not reciprocal > limit:
        return False
    # Strict diagonal dominance gives a cheap inverse-norm bound.
    if 2*matrix.diagonal().min()-norm > limit*norm:
        return True
    # Norm estimation can miss differences of nearly identical rows.
    # Use ||A^-1|| <= ||X|| / (1 - ||I - A X||) for defect below one.
    # This is still a floating-point screen, not interval arithmetic.
    identity = np.eye(len(matrix))
    inverse = cho_solve((lower, True), identity, check_finite=False)
    condition = norm*np.linalg.norm(inverse, 1)
    if not condition*limit < 1:
        return False
    defect = np.linalg.norm(identity-matrix @ inverse, 1)
    return defect+condition*(limit+2*len(matrix)*np.finfo(float).eps) < 1


def _window_root(corr):
    """Screen Cholesky with a reciprocal 1-norm condition estimate."""
    matrix = (corr+corr.T)/2
    try:
        lower = np.linalg.cholesky(matrix)
    except np.linalg.LinAlgError:
        pass  # A rounded nonpositive pivot may be spurious.
    else:
        if _window_resolved(matrix, lower):
            return lower
    try:
        if (len(corr) > 2 and not np.all(corr[0, 1:] == corr[0, 1])
                and np.array_equal(corr, corr.T)
                and np.array_equal(corr[1:, 1:], corr[:-1, :-1])):
            return _lag_root(corr[0])
        if len(corr) > 2 and not np.all(corr[~np.eye(len(corr), dtype=bool)] == corr[0, 1]):
            return _dense_window_root(corr)
        return _contrast_root(corr, range(len(corr)))[0]
    except ValueError as exc:
        raise ValueError("window_correlation must be positive definite") from exc


def _remove_baseline(values, q):
    raw = values.reshape(len(q), -1)
    return (raw-q @ (q.T @ raw)).reshape(values.shape)


def _reconstruct(channels, readings, ids, lower, noise, time, projection, train, u, basis,
                 factors, temporal, baseline):
    """Estimate initial coordinates and every channel, using only layout readings."""
    names = list(channels)
    data = np.stack([readings[names[i]] for i in ids], axis=0)
    if baseline is not None:
        # Both nuisance spaces include an independent constant per channel.
        # Cancel large zeros before either whitening solve. Same-sign values
        # within a factor of two subtract exactly (Sterbenz).
        first = data[:, :1]
        magnitude = abs(data)
        close = ((np.signbit(data) == np.signbit(first)) &
                 (magnitude/2 <= abs(first)) & (abs(first)/2 <= magnitude))
        zeros = np.where(close.all(axis=1), first[:, 0], 0.)
        data = data-zeros[:, None]
    transformed = np.linalg.solve(lower, data).T
    if temporal is not None:
        transformed = solve_triangular(temporal, transformed, lower=True)
    lost = 0
    if baseline is not None:
        q, r = baseline
        transformed = _remove_baseline(transformed, q)
        lost = len(ids)*len(r)
    white = transformed.ravel()
    amplitudes = basis @ (u.T @ white)
    residual = train @ amplitudes - white
    fit = dict(initial_m_sqrt_kg=amplitudes.reshape(len(projection), -1).tolist(),
               covariance_m2_kg=(basis @ basis.T).tolist(),
               degrees_of_freedom=len(white)-len(amplitudes)-lost,
               whitened_residual_squared=float(residual @ residual), channels={})
    local_noise = np.linalg.solve(lower, noise[ids])
    local_u = u.reshape(len(time), len(ids), -1)
    if baseline is not None:
        local_u = _remove_baseline(local_u, q)
    if factors:
        # Propagate additional acquisition uncertainty at fixed estimator weights.
        sensitivity = np.linalg.solve(lower.T, local_u) @ basis.T
        if temporal is not None:
            raw = solve_triangular(temporal.T, sensitivity.reshape(len(time), -1))
            sensitivity = raw.reshape(sensitivity.shape)
        additional = np.zeros((len(amplitudes), len(amplitudes)))
        for j, idx in enumerate(ids):
            if names[idx] in factors:
                response = factors[names[idx]].T @ sensitivity[:, j]
                additional += response.T @ response
        fit["log_covariance_m2_kg"] = additional.tolist()
    white_u = local_u
    if temporal is not None:
        # Cross covariance of raw observations with the whitened design rows.
        local_u = (temporal @ local_u.reshape(len(time), -1)).reshape(local_u.shape)
    for i, name in enumerate(names):
        sensor = (time*projection[None, :, i, None]).reshape(len(time), -1)
        prediction = sensor @ amplitudes
        gain = sensor @ basis
        variance = np.sum(gain**2, axis=1)
        row = dict(training=i in ids, predicted_m=prediction.tolist(),
                   prediction_std_m=np.sqrt(variance).tolist())
        if factors:
            log_variance = np.einsum("ti,ti->t", sensor @ additional, sensor)
            row["combined_prediction_std_m"] = np.sqrt(np.maximum(variance+log_variance, 0.)).tolist()
        if name in readings:
            row["error_m"] = (prediction-readings[name]).tolist()
            if baseline is not None and i in ids:
                origin = zeros[ids.index(i)]
                difference = (readings[name]-origin)-prediction
                if temporal is not None:
                    difference = solve_triangular(temporal, difference, lower=True)
                coeff = solve_triangular(r, q.T @ difference)
                row["zero_at_release_m"] = float(coeff[0]+origin)
                if len(coeff) == 2:
                    row["drift_m_s"] = float(coeff[1])
            shared = np.einsum("ti,tji,j->t", gain, local_u, local_noise @ noise[i])
            scale = variance + noise[i] @ noise[i]
            error2 = scale - 2*shared
            # Only revisit cancellation-prone rows. Subtract maps on common
            # white innovations before squaring, without forming a Kronecker matrix.
            for t in np.flatnonzero(error2 <= np.sqrt(np.finfo(float).eps)*scale):
                delta = (white_u @ gain[t]) @ local_noise
                if temporal is None:
                    delta[t] -= noise[i]
                else:
                    delta -= temporal[t, :, None]*noise[i]
                error2[t] = np.sum(delta**2)
            row["error_std_m"] = np.sqrt(error2).tolist()
            if factors:
                total = error2 + log_variance
                if name in factors:
                    factor = factors[name]
                    measured = np.asarray(factor.multiply(factor).sum(axis=1)).ravel()
                    total += measured
                    if i in ids:
                        response = factor.T @ sensitivity[:, ids.index(i)]
                        cross = np.einsum("ti,ti->t", sensor, factor @ response)
                        total -= 2*cross
                        # Preserve tiny independent sample contributions even if
                        # a shared calibration term dominates the log covariance.
                        for t in np.flatnonzero(total <= np.sqrt(np.finfo(float).eps)*
                                                (log_variance + measured)):
                            total[t] = error2[t]
                            for j, idx in enumerate(ids):
                                if names[idx] in factors:
                                    weights = sensitivity[:, j] @ sensor[t]
                                    if idx == i:
                                        weights[t] -= 1
                                    delta = factors[names[idx]].T @ weights
                                    total[t] += delta @ delta
                row["combined_error_std_m"] = np.sqrt(total).tolist()
        fit["channels"][name] = row
    return fit


def _sampling_grid(windows, samples):
    """Sparse linear interpolation weights, including shared ADC samples."""
    from scipy.sparse import csr_matrix
    t = np.asarray(samples, float)
    if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0)
            or t[0] < 0 or t[0] > windows[0][0] or t[-1] < windows[-1][1]):
        raise ValueError("use increasing nonnegative sample_times_s covering all windows")
    indices, weights, pointers = [], [], [0]
    for a, b in windows:
        first = np.searchsorted(t, a, side="right")-1
        last = np.searchsorted(t, b)
        knots = t[first:last+1]
        left = np.maximum(knots[:-1], a)
        right = np.minimum(knots[1:], b)
        fraction = ((left-knots[:-1])+(right-knots[:-1]))/(2*np.diff(knots))
        width = (right-left)/(b-a)
        weights.extend(np.r_[width*(1-fraction), 0.] + np.r_[0., width*fraction])
        indices.extend(range(first, last+1))
        pointers.append(len(weights))
    # Keep record endpoints for clock validation, skip unused interior samples.
    used, remap = np.unique([*indices, 0, len(t)-1], return_inverse=True)
    matrix = csr_matrix((weights, remap[:-2], pointers), shape=(len(windows), len(used)))
    return t[used], matrix, used


def _point_history(hz, damping, t, cutoff, skew, ppm):
    """Response at actual sampling instants before interpolation."""
    actual = t*(1.+ppm*1.e-6)+skew
    if actual[0] < 0 or not np.isfinite(actual).all() or np.any(np.diff(actual) <= 0):
        raise ValueError("sample_skew_s and sample_drift_ppm must preserve increasing nonnegative times")
    beta = np.sqrt(1-damping**2)
    pole = 2*np.pi*hz*(-damping+1j*beta)
    values = np.exp(actual[:, None]*pole)
    if cutoff is not None:
        rate = 2*np.pi*cutoff
        values = (rate*values + pole*np.exp(-rate*actual[:, None]))/(rate+pole)
    velocity = values.imag/beta
    return np.stack((values.real+damping*velocity, velocity), axis=-1)


def _sample_moments(hz, scale, damping, grid, cutoff, skew, ppm, shared, local):
    """Exact sign expansion for a common and an independent two-point clock."""
    t, weights, _ = grid

    residuals = None
    if shared or local:
        actual = t*(1.+ppm*1.e-6)+skew
        earliest = actual-(shared+local)
        if (earliest[0] < 0 or not np.isfinite(actual+shared+local).all()
                or np.any(np.diff(actual) <= 0)):
            raise ValueError("sample_skew_s and sample_drift_ppm must preserve increasing nonnegative times")
        beta = np.sqrt(1-damping**2)
        pole = 2*np.pi*(hz*scale)*(-damping+1j*beta)

        def expansion(p):
            # Factor at the earliest sample to avoid growing exponentials.
            # Differences survive even when t +/- jitter rounds back to t.
            start = np.exp(earliest[:, None]*p)
            x = .5*np.expm1(p*(2*shared))
            y = .5*np.expm1(p*(2*local))
            return (start*(1+x)*(1+y), start*x*(1+y), start*(1+x)*y, start*x*y)

        terms = expansion(pole)
        if cutoff is not None:
            rate = 2*np.pi*cutoff
            terms = [(rate*z+pole*w)/(rate+pole) for z, w in zip(terms, expansion(-rate))]

        def coordinates(z):
            velocity = z.imag/beta
            return np.stack((z.real+damping*velocity, velocity/scale), axis=-1)

        values = coordinates(terms[0])
        residuals = (coordinates(terms[1]) if shared else None,
                     coordinates(terms[2]) if local else None,
                     coordinates(terms[3]) if local and shared else None)
    else:
        values = _point_history(hz*scale, damping, t, cutoff, skew, ppm)
        values[:, :, 1] /= scale
    means = (weights @ values.reshape(len(t), -1)).reshape(weights.shape[0], len(hz), 2)
    return means, residuals


def _sample_parameters(params, channels, key):
    values = params.get(key, {})
    if key in params and (
            "sample_times_s" not in params or not isinstance(values, dict) or not values
            or not values.keys() <= channels.keys()
            or any(type(v) not in (int, float) or not np.isfinite(v) for v in values.values())):
        raise ValueError(f"{key} needs finite values by known channel and sample_times_s")
    return [values.get(name, 0.) for name in channels]


def _changes(cases, ringdown, hz, time, temporal, baseline, channels):
    if cases is None:
        return {}
    if not isinstance(cases, dict) or not cases or ringdown is None:
        raise ValueError("use named parameter_cases with ringdown")
    changes = {}
    for label, params in cases.items():
        _label(label)
        if not isinstance(params, dict):
            raise ValueError("parameter_cases need named objects")
        trials = [params]
        if "trigger_s" in params:
            base = params.copy()
            trigger = base.pop("trigger_s")
            if ("sample_times_s" not in base or not isinstance(trigger, dict)
                    or set(trigger) != {"sample", "open", "close"}
                    or any(type(v) not in (int, float) or not np.isfinite(v) for v in trigger.values())):
                raise ValueError("trigger_s needs finite sample, open and close with sample_times_s")
            windows = np.asarray(base.get("exposure_windows_s", ringdown["windows_s"]), float)
            if windows.shape != (len(time), 2):
                raise ValueError("trigger_s needs one exposure per nominal window")
            skew = _sample_parameters(base, channels, "sample_skew_s")
            trials = []
            for sign in (-1., 1.):
                edges = windows+sign*np.array([trigger["open"], trigger["close"]])
                offsets = {k: v+sign*trigger["sample"] for k, v in zip(channels, skew)}
                trials.append(dict(base, exposure_windows_s=edges, sample_skew_s=offsets))
        changes[label] = [_conditional_change(p, ringdown, hz, time, temporal, baseline, channels)
                          for p in trials]
    return changes


def _filtered_tail(hz, damping, actual, cutoff):
    """First-order filter initialized at displacement, minus that constant."""
    from scipy.special import hyp1f1

    # Filter t^k from zero. Its normalized response is
    # F_k(x) = x integral_0^1 exp(-x(1-s)) s^k ds, x = rate*t.
    # Use forward recurrence only where k/x is safely below one.
    x = 2*np.pi*cutoff*actual
    small = x <= 32.
    response = -np.expm1(-x)
    phase = actual[:, None]*(2*np.pi*hz)
    power = np.ones_like(phase)
    result = np.zeros((*phase.shape, 2))
    position, velocity = 0., 1.
    for k in range(1, 14):
        response[small] = x[small]/(k+1)*hyp1f1(1, k+2, -x[small])
        response[~small] = 1.-k*response[~small]/x[~small]
        power *= phase/k
        result += (power*response[:, None])[..., None]*[position, velocity]
        position, velocity = -velocity, position-2*damping*velocity
    return result


def _sample_remainder(hz, scale, damping, grid, skew, ppm, shared, independent, cutoff):
    """Average short oscillator tails after removing the affine clock response."""
    t, weights, _ = grid
    center = t*(1.+ppm*1.e-6)+skew
    result = np.zeros((len(t), len(hz), 2))
    # Correlation changes covariance, but only the marginal signs enter the mean.
    for common in (-shared, shared):
        for local in (-independent, independent):
            actual = center+(common+local)
            if cutoff is None:
                result += .25*_drift_remainder(hz*scale, np.column_stack((actual, actual)), damping)
            else:
                result += .25*_filtered_tail(hz*scale, damping, actual, cutoff)
    result[:, :, 1] /= scale
    return (weights @ result.reshape(len(t), -1)).reshape(weights.shape[0], len(hz), 2)


def _conditional_change(params, ringdown, hz, time, temporal, baseline, channels):
    optional = {"sample_times_s", "lowpass_Hz", "sample_skew_s", "sample_drift_ppm",
                "sample_std_m", "shared_jitter_s", "channel_jitter_s", "jitter_correlation",
                "exposure_windows_s", "shared_ticks"}
    if not isinstance(params, dict) or set(params)-optional != {"frequency_scale", "damping_ratio"}:
        raise ValueError("parameter_cases need frequency_scale and damping_ratio")
    offsets = _sample_parameters(params, channels, "sample_skew_s")
    drift = _sample_parameters(params, channels, "sample_drift_ppm")
    sigma = _sample_parameters(params, channels, "sample_std_m")
    if min(sigma) < 0:
        raise ValueError("sample_std_m must be nonnegative")
    local = _sample_parameters(params, channels, "channel_jitter_s")
    shared = params.get("shared_jitter_s", 0.)
    if min(local) < 0 or ("shared_jitter_s" in params and (
            "sample_times_s" not in params or type(shared) not in (float, int)
            or not 0 <= shared < np.inf)):
        raise ValueError("use nonnegative shared_jitter_s and channel_jitter_s with sample_times_s")
    rho = params.get("jitter_correlation", 0.)
    if "jitter_correlation" in params and (
            type(rho) not in (float, int) or not -1 <= rho <= 1 or
            not {"shared_jitter_s", "channel_jitter_s"}.intersection(params)):
        raise ValueError("jitter_correlation needs jitter amplitudes and a value in [-1,1]")
    windows = params.get("exposure_windows_s", ringdown["windows_s"])
    cutoff = params.get("lowpass_Hz")
    if "lowpass_Hz" in params and ("sample_times_s" not in params or
                                   type(cutoff) not in (float, int) or not 0 < cutoff < np.inf):
        raise ValueError("use positive finite lowpass_Hz with sample_times_s")
    scale = params["frequency_scale"]
    if type(scale) not in (float, int) or not 0 < scale < np.inf:
        raise ValueError("use positive finite frequency_scale")
    changed = _history(hz*scale, windows, params["damping_ratio"])
    if len(changed) != len(time):
        raise ValueError("exposure_windows_s must retain the nominal window count")
    samples = params.get("sample_times_s")
    records = {}
    keys = [None]*len(channels)
    if isinstance(samples, dict):
        if samples.keys() != channels.keys():
            raise ValueError("sample_times_s needs a record for every channel")
        if shared and "shared_ticks" not in params:
            raise ValueError("shared_jitter_s needs common sample_times_s or shared_ticks")
        keys = list(channels)
        records = samples
    elif "sample_times_s" in params:
        records = {None: samples}
    grids = {key: _sampling_grid(windows, record) for key, record in records.items()}
    master = None
    if "shared_ticks" in params:
        ticks = params["shared_ticks"]
        if (not shared or not isinstance(samples, dict) or not isinstance(ticks, dict)
                or ticks.keys() != channels.keys()):
            raise ValueError("shared_ticks needs shared jitter and per-channel sample times")
        selected = []
        for name in channels:
            seq = ticks[name]
            if (not isinstance(seq, list) or len(seq) != len(samples[name])
                    or any(type(i) is not int or not 0 <= i < 2**63 for i in seq)
                    or any(a >= b for a, b in zip(seq, seq[1:]))):
                raise ValueError("shared_ticks requires increasing nonnegative int64 ticks per sample")
            selected.append(np.array(seq, dtype=np.int64)[grids[name][2]])
        union = np.unique(np.concatenate(selected))
        # Integer powers preserve the parity of long gaps even for rho=-1.
        def transition(indices):
            if not rho:
                return None
            gaps = np.diff(indices)
            values = np.power(abs(float(rho)), gaps)
            if rho < 0:
                values[gaps % 2 == 1] *= -1
            return values
        master = (len(union), [np.searchsorted(union, seq) for seq in selected],
                  transition(union), [transition(seq) for seq in selected])
    # Preserve physical initial velocities, using nominal v/omega coordinates.
    changed[:, :, 1] /= scale
    delta = changed-time
    by_offset, residuals = {}, {}
    clocks = list(zip(offsets, drift, local, keys))
    for skew, ppm, independent, key in set(clocks):
        weighted = delta
        if grids:
            grid = grids[key]
            if shared or independent:
                t = np.asarray(records[key], float)
                span = shared+independent
                if (t[0]*(1+ppm*1.e-6)+skew < span or
                        np.min(np.diff(t))*(1+ppm*1.e-6) <= 2*span):
                    raise ValueError("jitter needs time after release and separated samples")
            measured, terms = _sample_moments(hz, scale, params["damping_ratio"], grid,
                                              cutoff, skew, ppm, shared, independent)
            residuals[skew, ppm, independent, key] = terms
            weighted = measured-time
            if baseline is not None and baseline[0].shape[1] == 2:
                end = grid[0][-1]*(1.+ppm*1.e-6)+skew+shared+independent
                span = max(ringdown["windows_s"][-1][1], scale*end)
                short = 2*np.pi*hz*span <= .125
                if short.any():
                    sampled = _sample_remainder(hz[short], scale, params["damping_ratio"],
                                                grid, skew, ppm, shared, independent, cutoff)
                    if cutoff is None:
                        # Interpolation reproduces affine time. Only the shift
                        # in exposure centers can escape the nominal baseline.
                        shift = np.mean(np.asarray(windows)-ringdown["windows_s"], axis=1)
                        sampled[:, :, 1] += shift[:, None]*(1.+ppm*1.e-6)*(2*np.pi*hz[short])
                    weighted[:, short] = sampled-_drift_remainder(hz[short], **ringdown)
        if temporal is not None:
            raw = solve_triangular(temporal, weighted.reshape(len(time), -1), lower=True)
            weighted = raw.reshape(delta.shape)
        if baseline is not None:
            weighted = _remove_baseline(weighted, baseline[0])
        by_offset[skew, ppm, independent, key] = weighted
    adc = None
    if "sample_std_m" in params or shared or any(local):
        transitions = {k: np.power(float(rho), np.diff(g[2])) if rho else None
                       for k, g in grids.items()}
        adc = (sigma, [grids[k][1] for k in keys], [residuals[c] for c in clocks],
               [transitions[k] for k in keys], master)
    return delta, [by_offset[key] for key in clocks], adc


def _clock_gram(effect, transitions):
    """Accumulate response covariance via uncorrelated Markov innovations."""
    if transitions is not None:
        # Sign i+1 regresses on sign i with coefficient a, innovation
        # variance 1-a². Back-propagate before scaling each innovation.
        for i in range(len(transitions)-1, -1, -1):
            effect[i] += transitions[i]*effect[i+1]
        effect[1:] *= np.sqrt(1.-transitions**2)[:, None, None]
    flat = effect.reshape(-1, effect.shape[-1])
    return flat.T @ flat


def _jitter_gram(ids, sensitivity, weights, residuals, projection, target, other, ratio, transitions, master):
    """Sum squared response matrices after combining the shared sign across sensors."""
    count = 2*len(projection)
    gram = np.zeros((count, count))
    common = None
    order = np.r_[target, other]
    for j, i in enumerate(ids):
        if residuals[i] is None:
            continue
        jac = weights[i].T @ sensitivity[:, j]
        for k, term in enumerate(residuals[i]):
            if term is None:
                continue
            response = term[:, order]*projection[order, i, None]
            response[:, len(target):] *= ratio
            effect = jac[:, :, None]*response.reshape(len(jac), 1, count)
            if k == 0:
                if common is None:
                    common = (np.zeros_like(effect) if master is None else
                              np.zeros((master[0], *effect.shape[1:])))
                if master is None:
                    common += effect
                else:
                    common[master[1][i]] += effect
            else:
                # Product correlation uses both local and shared tick gaps.
                coeff = transitions[i]
                if k == 2 and coeff is not None:
                    coeff = coeff**2 if master is None else coeff*master[3][i]
                gram += _clock_gram(effect, coeff)
    return gram if common is None else gram + _clock_gram(
        common, transitions[0] if master is None else master[2])


def _bias(changes, channels, time, projection, ids, lower, estimator, target, other, leakage,
          ratio, temporal, baseline):
    sensitivity = None
    result = {}
    for label, trials in changes.items():
        effects = []
        measurements = []
        delta = 0.
        for physical, weighted, adc in trials:
            delta += physical[:, target]/len(trials)
            # Assemble each physical channel before whitening mixes distinct clocks.
            raw = np.stack([weighted[i]*projection[:, i, None] for i in ids])
            white = solve_triangular(lower, raw.reshape(len(ids), -1), lower=True)
            effects.append(white.reshape(raw.shape).swapaxes(0, 1))
            if adc is not None:
                measurements.append(adc)
        change = effects[0] if len(effects) == 1 else .5*(effects[0]+effects[1])
        diff = change[:, :, target]
        bias = estimator @ diff.reshape(estimator.shape[1], -1)
        peak = {}
        for i, name in enumerate(channels):
            factors = projection[None, target, i, None]
            nominal = (time*factors).reshape(len(time), -1)
            actual_change = (delta*factors).reshape(len(time), -1)
            error = nominal @ bias - actual_change
            peak[name] = float(np.linalg.norm(error, axis=1).max())
        result[label] = dict(initial_bias_gain=float(np.linalg.norm(bias, ord=2)),
                             peak_error_per_sqrt_kg=peak)
        gram = None
        if measurements:
            if sensitivity is None:
                # Adjoint of baseline removal, temporal and channel whitening.
                jac = estimator.T.reshape(len(time), len(ids), -1)
                if baseline is not None:
                    jac = _remove_baseline(jac, baseline[0])
                if temporal is not None:
                    jac = solve_triangular(temporal.T, jac.reshape(len(time), -1)).reshape(jac.shape)
                sensitivity = np.linalg.solve(lower.T, jac)
            variance = 0.
            for sigma, weights, residuals, transitions, master in measurements:
                for j, i in enumerate(ids):
                    if sigma[i]:
                        variance += np.sum((sigma[i]*(weights[i].T @ sensitivity[:, j]))**2)/len(trials)
                if any(r is not None for r in residuals):
                    part = _jitter_gram(ids, sensitivity, weights, residuals, projection, target, other,
                                        ratio, transitions, master)/len(trials)
                    gram = part if gram is None else gram+part
            result[label]["adc_rms_m_sqrt_kg"] = float(np.sqrt(variance))
        if ratio is not None:
            # The same physical change affects omitted modes too.
            shifted = leakage + estimator @ change[:, :, other].reshape(estimator.shape[1], -1)
            joint = np.column_stack((bias, ratio*shifted))
            gain = float(np.linalg.norm(joint, ord=2))
            if len(effects) == 2:
                # Between-trigger covariance is the squared half-difference
                # of conditional maps for the same initial state.
                diff = .5*(effects[1]-effects[0])
                diff[:, :, other] *= ratio
                ordered = diff[:, :, np.r_[target, other]]
                trigger = estimator @ ordered.reshape(estimator.shape[1], -1)
                result[label]["trigger_gain"] = float(np.linalg.norm(trigger, ord=2))
                part = trigger.T @ trigger
                gram = part if gram is None else gram+part
            if gram is not None:
                result[label]["mean_joint_gain"] = gain
                result[label]["jitter_gain"] = float(np.sqrt(np.linalg.eigvalsh(gram)[-1]))
                gain = float(np.sqrt(np.linalg.eigvalsh(joint.T @ joint + gram)[-1]))
            result[label]["joint_gain"] = gain
    return result


def _redundancy(evaluate, channels, *, candidates, count, max_layouts, max_joint_gain=None):
    """Minimize worst initial-state noise or budgeted RMS across single losses."""
    if (not isinstance(candidates, list) or not set(candidates) <= channels.keys()
            or len(candidates) != len(set(candidates)) or type(count) is not int
            or not 2 <= count <= len(candidates)):
        raise ValueError("use distinct candidate channels and count between 2 and their number")
    total = comb(len(candidates), count)
    if type(max_layouts) is not int or total > max_layouts:
        raise ValueError(f"redundancy needs max_layouts of at least {total}")
    if max_joint_gain is not None and (
            type(max_joint_gain) not in (int, float) or not 0 <= max_joint_gain < np.inf):
        raise ValueError("use a finite nonnegative max_joint_gain")
    cache = {}

    def score(group):
        if group not in cache:
            row = evaluate(list(group), False)
            cache[group] = {key: row[key] for key in
                            ("rank", "worst_noise_std_m_sqrt_kg", "leakage_gain")}
            if row.get("parameter_bias"):
                cache[group]["initial_bias_gain"] = {
                    label: value["initial_bias_gain"] for label, value in row["parameter_bias"].items()}
            if "worst_rms_m_sqrt_kg" in row:
                cache[group]["worst_rms_m_sqrt_kg"] = row["worst_rms_m_sqrt_kg"]
            if "joint_gain" in row:
                cache[group]["joint_gain"] = row["joint_gain"]
        return cache[group]

    best = None
    feasible = accepted = 0
    for group in combinations(candidates, count):
        intact = score(group)
        lost = {name: score(group[:i]+group[i+1:]) for i, name in enumerate(group)}
        scores = [intact, *lost.values()]
        if any(row["worst_noise_std_m_sqrt_kg"] is None for row in scores):
            continue
        feasible += 1
        if max_joint_gain is not None and max(row["joint_gain"] for row in scores) > max_joint_gain:
            continue
        accepted += 1
        worst = max(row["worst_noise_std_m_sqrt_kg"] for row in scores)
        metric = "worst_rms_m_sqrt_kg" if "worst_rms_m_sqrt_kg" in intact else "worst_noise_std_m_sqrt_kg"
        value = max(row[metric] for row in scores)
        if best is None or value < best[metric]:
            best = dict(channels=list(group), intact=intact, lost=lost,
                        worst_noise_std_m_sqrt_kg=worst)
            best[metric] = value
    extra = {}
    if max_joint_gain is not None:
        extra = dict(max_joint_gain=max_joint_gain, within_joint_limit=accepted)
    return dict(layouts=total, full_rank_after_any_loss=feasible, **extra,
                distinct_evaluations=len(cache), best=best)


def solve(*, model, channels, layouts, target, cluster_Hz, rank_rtol, tolerance_m,
          noise_m2, source, frame, ringdown=None, readings_m=None, sensor_logs=None,
          window_correlation=None, fit_baseline=None, parameter_cases=None, redundancy=None,
          omitted_ratio=None, state_budget_m_sqrt_kg=None):
    """Quantify training noise and unresolved-mode leakage without fitting observed shapes."""
    if model["kind"] != "solid_modes" or _label(frame) != model["frame"]:
        raise ValueError("use solid_modes and transform sensors to its frame")
    _label(source)
    _label(model["metadata"]["source"])
    if not isinstance(layouts, dict) or not layouts:
        raise ValueError("provide named layouts")
    _vector([cluster_Hz, rank_rtol, tolerance_m], 3, "limits")
    if cluster_Hz < 0 or tolerance_m < 0 or not 0 < rank_rtol < 1:
        raise ValueError("use nonnegative tolerances and rank_rtol in (0,1)")
    result = run_model(model)
    hz = np.array(result["frequency_Hz"])
    if (not isinstance(target, list) or not target or
            any(type(i) is not int or not 0 <= i < len(hz) for i in target)
            or len(set(target)) != len(target)):
        raise ValueError("choose distinct zero-based target mode indices")
    other = np.setdiff1d(np.arange(len(hz)), target)
    if np.any(abs(hz[target, None]-hz[other]) <= cluster_Hz):
        raise ValueError("include the whole returned frequency cluster")
    projected, offsets = _project(model, channels, np.array(result["mode_shapes"]),
                                  tolerance_m, result.get("mid_edges"))
    time = np.ones((1, len(hz), 1))
    if ringdown is not None:
        time = _history(hz, **ringdown)
    extra = {}
    temporal = None
    white_time = time
    if window_correlation is not None:
        corr = np.asarray(window_correlation, float)
        if (ringdown is None or corr.shape != (len(time), len(time))
                or not np.isfinite(corr).all() or not np.allclose(corr, corr.T, atol=1e-12, rtol=0)
                or not np.allclose(corr.diagonal(), 1., atol=1e-12, rtol=0)):
            raise ValueError("provide a finite symmetric unit-diagonal ringdown window_correlation")
        temporal = _window_root(corr)
        raw = solve_triangular(temporal, time.reshape(len(time), -1), lower=True)
        white_time = raw.reshape(time.shape)
        extra["window_correlation"] = corr.tolist()
    baseline = None
    original = white_time
    if fit_baseline is not None:
        if ringdown is None or fit_baseline not in ("constant", "linear"):
            raise ValueError("fit_baseline needs ringdown and constant or linear")
        mid = np.mean(ringdown["windows_s"], axis=1)
        offsets_design = np.ones((len(time), 1))
        if fit_baseline == "linear":
            offsets_design = np.column_stack((offsets_design, mid))
        if len(time) < offsets_design.shape[1]:
            raise ValueError("too few windows for fit_baseline")
        if temporal is not None:
            offsets_design = solve_triangular(temporal, offsets_design, lower=True)
        baseline = np.linalg.qr(offsets_design)
        if fit_baseline == "linear":
            # Avoid subtracting nearly equal order-one displacements after
            # whitening. Keep original for the unchanged rank threshold.
            short = 2*np.pi*hz*ringdown["windows_s"][-1][1] <= .125
            if short.any():
                remainder = _drift_remainder(hz[short], **ringdown)
                if temporal is not None:
                    raw = solve_triangular(temporal, remainder.reshape(len(time), -1), lower=True)
                    remainder = raw.reshape(remainder.shape)
                white_time = white_time.copy()
                white_time[:, short] = remainder
        white_time = _remove_baseline(white_time, baseline[0])
        extra["fit_baseline"] = fit_baseline
    if redundancy is not None and not isinstance(redundancy, dict):
        raise ValueError("provide redundancy as a mapping")
    if omitted_ratio is not None:
        if type(omitted_ratio) not in (float, int) or not 0 <= omitted_ratio < np.inf:
            raise ValueError("use a finite nonnegative omitted_ratio")
        extra["omitted_ratio"] = omitted_ratio
    elif redundancy is not None and redundancy.get("max_joint_gain") is not None:
        raise ValueError("max_joint_gain requires omitted_ratio")
    changes = _changes(parameter_cases, ringdown, hz, time, temporal, baseline, channels)
    if omitted_ratio is None and any({"shared_jitter_s", "channel_jitter_s", "trigger_s"}.intersection(p)
                                     for p in (parameter_cases or {}).values()):
        raise ValueError("jitter needs omitted_ratio for joint RMS gain")
    budget = state_budget_m_sqrt_kg
    if budget is not None:
        if omitted_ratio is None or type(budget) not in (float, int) or not 0 <= budget < np.inf:
            raise ValueError("use nonnegative finite state_budget_m_sqrt_kg with omitted_ratio")
        extra["state_budget_m_sqrt_kg"] = budget
    if changes:
        extra["parameter_cases"] = parameter_cases
    factors = {}
    if sensor_logs is not None:
        from .sensor_log import _reduce_logs
        if readings_m is not None or ringdown is None:
            raise ValueError("use sensor_logs with ringdown and without readings_m")
        logs, factors = _reduce_logs(ringdown["windows_s"], sensor_logs)
        readings_m = {key: row["readings_m"] for key, row in logs.items()}
        extra["sensor_logs"] = logs
    if readings_m is not None:
        if not isinstance(readings_m, dict) or not readings_m.keys() <= channels.keys():
            raise ValueError("readings_m requires known channel names")
        readings_m = {name: _vector(values, len(time), name) for name, values in readings_m.items()}
    width = time.shape[-1]
    columns = width*len(target)

    def evaluate(sensors, reconstruct):
        if (not isinstance(sensors, list) or not sensors or len(set(sensors)) != len(sensors)
                or not set(sensors).issubset(channels)):
            raise ValueError("each layout needs distinct known sensors")
        ids = [list(channels).index(s) for s in sensors]
        if reconstruct and readings_m is not None and not set(sensors) <= readings_m.keys():
            raise ValueError("provide readings_m for every sensor of each layout")
        lower, noise = _channel_noise(noise_m2, channels, ids)
        observed = np.linalg.solve(lower, projected[:, ids].T)
        design = observed[None, :, :, None] * white_time[:, None]
        design = design.reshape(len(time)*len(ids), len(hz), width)
        train = design[:, target].reshape(len(design), columns)
        u, gains, vt = np.linalg.svd(train, full_matrices=False)
        scale = gains[0]
        if baseline is not None:
            # A fully confounded mode leaves only roundoff after projection.
            raw = observed[None, :, target, None]*original[:, None, target, :]
            scale = np.linalg.norm(raw.reshape(len(design), columns), ord=2)
        rank = int(np.sum(gains > scale*rank_rtol))
        row = dict(channels=sensors, rank=rank, nullity=columns-rank,
                   whitened_singular_values=gains.tolist(), noise_rms_m_sqrt_kg=None,
                   worst_noise_std_m_sqrt_kg=None, leakage_gain=None)
        if rank == columns:
            # Whitened unit covariance -> mode coefficient SDs 1/s in principal axes.
            row["noise_rms_m_sqrt_kg"] = float(np.linalg.norm(1/gains))
            row["worst_noise_std_m_sqrt_kg"] = float(1/gains[-1])
            leakage = (vt.T/gains) @ (u.T @ design[:, other].reshape(len(design), -1))
            row["leakage_gain"] = float(np.linalg.norm(leakage, ord=2)) if other.size else 0.
            row["per_mode_leakage_gain"] = [
                float(np.linalg.norm(leakage[:, i:i+width], ord=2))
                for i in range(0, leakage.shape[1], width)]
        if changes:
            row["parameter_bias"] = (_bias(changes, channels, time[:, target], projected,
                                            ids, lower, (vt.T/gains) @ u.T, target, other,
                                            leakage, omitted_ratio, temporal, baseline)
                                     if rank == columns else None)
        if omitted_ratio is not None:
            row["joint_gain"] = None
            if rank == columns:
                gains_by_case = [r["joint_gain"] for r in row.get("parameter_bias", {}).values()]
                row["joint_gain"] = max([omitted_ratio*row["leakage_gain"], *gains_by_case])
        if budget is not None:
            row["worst_rms_m_sqrt_kg"] = None
            if rank == columns:
                base_noise = row["noise_rms_m_sqrt_kg"]
                worst = np.hypot(base_noise, budget*omitted_ratio*row["leakage_gain"])
                for scenario in row.get("parameter_bias", {}).values():
                    rms = np.hypot(np.hypot(base_noise, scenario.get("adc_rms_m_sqrt_kg", 0.)),
                                   budget*scenario["joint_gain"])
                    scenario["rms_m_sqrt_kg"] = float(rms)
                    worst = max(worst, rms)
                row["worst_rms_m_sqrt_kg"] = float(worst)
        if reconstruct and readings_m is not None:
            row["fit"] = (_reconstruct(channels, readings_m, ids, lower, noise, time[:, target],
                                       projected[target], train, u, vt.T/gains, factors,
                                       temporal, baseline)
                          if rank == columns else None)
        return row

    rows = {_label(name): evaluate(sensors, True) for name, sensors in layouts.items()}
    if redundancy is not None:
        extra["redundancy"] = _redundancy(evaluate, channels, **redundancy)
    return dict(source=source, model_source=model["metadata"]["source"], frame=frame,
                frequency_Hz=hz.tolist(), target=target, other=other.tolist(), offsets_m=offsets,
                coordinates=["position", "velocity_over_omega"][:width], ringdown=ringdown,
                upper_neighbor_returned=max(target) < len(hz)-1, layouts=rows, **extra)
