"""Uniform finite exposures of a fixed beam at two independently timed probes."""
import math

import numpy as np

from .frame import _array


def _average(window, times_s=None, z_m=None, tones=None):
    start, stop = _array(window, (2,), "window_s")
    if stop <= start:
        raise ValueError("window_s requires start < stop")
    total = 0.
    if times_s is not None or z_m is not None:
        t = np.asarray(times_s, float)
        if (t.ndim != 1 or len(t) < 2 or not np.isfinite(t).all()
                or np.any(np.diff(t) <= 0)):
            raise ValueError("times_s must increase strictly with at least two samples")
        z = _array(z_m, t.shape, "z_m")
        if start < t[0] or stop > t[-1]:
            raise ValueError("extend sample coverage to both shutter endpoints")
        knots = np.r_[start, t[(t > start) & (t < stop)], stop]
        values = np.interp(knots, t, z)
        total = np.dot(np.diff(knots)/(stop-start), .5*(values[:-1]+values[1:]))
    elif tones is None:
        raise ValueError("supply a sampled trace or tones")
    if tones is not None:
        data = np.asarray(tones, float)
        if (data.ndim != 2 or data.shape[1] != 3 or not len(data)
                or not np.isfinite(data).all() or np.any(data[:, 0] < 0)):
            raise ValueError("tones require rows of nonnegative Hz, real m, imaginary m")
        f, real, imag = data.T
        phase = np.pi*f*(start+stop)
        total += np.dot(np.sinc(f*(stop-start)), real*np.cos(phase)-imag*np.sin(phase))
    return float(total)


def _sample(table, width, hz, label):
    rows = np.asarray(table, float)
    if (rows.ndim != 2 or not len(rows) or rows.shape[1] != width
            or not np.isfinite(rows).all() or rows[0, 0] < 0
            or np.any(np.diff(rows[:, 0]) <= 0)):
        raise ValueError(f"{label} needs {width} finite columns with increasing nonnegative Hz")
    grid = rows[:, 0]
    if hz[0] < grid[0] or hz[-1] > grid[-1]:
        raise ValueError(f"extend {label} coverage to all requested lines")
    right = np.searchsorted(grid, hz)
    left = right - (grid[right] != hz)
    brackets = np.column_stack((grid[left], grid[right]))
    z = rows[:, 1::2] + 1j*rows[:, 2::2]
    return np.column_stack([np.interp(hz, grid, col) for col in z.T]), brackets.tolist()


def synthesize(*, lines_Hz, inputs):
    """Map coherent base phasors to simultaneous near and far displacement tones."""
    hz = np.asarray(lines_Hz, float)
    if (hz.ndim != 1 or not len(hz) or not np.isfinite(hz).all()
            or hz[0] < 0 or np.any(np.diff(hz) <= 0)):
        raise ValueError("lines_Hz must increase strictly from a nonnegative frequency")
    if not isinstance(inputs, dict) or not inputs:
        raise ValueError("name at least one spectrum input")
    total = np.zeros((len(hz), 2), complex)
    coverage = {}
    for name, data in inputs.items():
        required = {"base_m", "transfer"}
        if (not isinstance(name, str) or not name.strip() or not isinstance(data, dict)
                or set(data) - {"delay_s"} != required):
            raise ValueError("each named input needs base_m, transfer and optional delay_s")
        base, b = _sample(data["base_m"], 3, hz, f"{name} base_m")
        gain, h = _sample(data["transfer"], 5, hz, f"{name} transfer")
        delay = float(_array(data.get("delay_s", 0.), (), "delay_s"))
        total += base * gain * np.exp(-2j*np.pi*hz[:, None]*delay)
        coverage[name] = dict(base_brackets_Hz=b, transfer_brackets_Hz=h, delay_s=delay)
    near, far = [np.column_stack((hz, z.real, z.imag)).tolist() for z in total.T]
    return dict(near_tones=near, far_tones=far, coverage=coverage)


def _factor(s):
    """Factor a one-sided cross density after normalizing individual powers."""
    if not np.allclose(s, s.conj().transpose(0, 2, 1), rtol=1e-12, atol=0):
        raise ValueError("cross density must be Hermitian at each frequency")
    power = s.diagonal(axis1=1, axis2=2).real
    if np.any(power < 0):
        raise ValueError("negative auto density")
    scale = np.sqrt(power)[:, :, None]
    denominator = scale*scale.transpose(0, 2, 1)
    if np.any((denominator == 0) & (s != 0)):
        raise ValueError("zero auto density requires zero cross density")
    normalized = np.divide(s, denominator, out=np.zeros_like(s), where=denominator > 0)
    if not np.isfinite(normalized).all() or np.any(abs(normalized) > 1+1e-12):
        raise ValueError("cross density exceeds coherence bound")
    values, modes = np.linalg.eigh((normalized+normalized.conj().transpose(0, 2, 1))/2)
    if values.min() < -1e-12:
        raise ValueError("cross density must be positive semidefinite")
    return scale*modes*np.sqrt(np.maximum(values, 0))[:, None, :]


def _density(frequencies_Hz, inputs, real_m2_Hz, imag_m2_Hz, subdivisions):
    hz = np.asarray(frequencies_Hz, float)
    if (hz.ndim != 1 or len(hz) < 2 or not np.isfinite(hz).all()
            or hz[0] < 0 or np.any(np.diff(hz) <= 0)):
        raise ValueError("use at least two increasing finite nonnegative frequencies_Hz")
    if not isinstance(inputs, list) or not inputs:
        raise ValueError("inputs must list channels in matrix order")
    names = set()
    for channel in inputs:
        name = channel.get("name") if isinstance(channel, dict) else None
        if not isinstance(name, str) or not name.strip() or name in names:
            raise ValueError("provide unique nonempty channel names")
        names.add(name)
    shape = (len(hz), len(inputs), len(inputs))
    s = (_array(real_m2_Hz, shape, "real_m2_Hz")
         + 1j*_array(imag_m2_Hz, shape, "imag_m2_Hz"))
    if hz[0] == 0 and s[0].imag.any():
        raise ValueError("zero frequency density must be real")
    if type(subdivisions) is not int or subdivisions < 1 or subdivisions & (subdivisions-1):
        raise ValueError("subdivisions must be an integer power of two starting at one")
    if subdivisions > 1:
        # Convex combinations preserve positive semidefiniteness. Interpolating
        # eigenvectors instead would depend on arbitrary phase and mode order.
        t = np.arange(subdivisions)/subdivisions
        grid = hz[:-1, None] + np.diff(hz)[:, None]*t
        hz = np.r_[grid.ravel(), hz[-1]]
        if (np.diff(hz) <= 0).any():
            raise ValueError("cannot resolve requested subdivisions in floating point")
        a = t[:, None, None]
        fine = s[:-1, None]*(1-a) + s[1:, None]*a
        s = np.concatenate((fine.reshape(-1, *shape[1:]), s[-1:]))
    return hz, _factor(s), _weights(hz)


def _weights(hz):
    widths = np.diff(hz)/2
    return np.r_[widths, 0]+np.r_[0, widths]


def _random(windows, baseline, *, frequencies_Hz, inputs, real_m2_Hz, imag_m2_Hz,
            subdivisions=1, bands_Hz=None, segment_record=None, sampling=None):
    hz, factor, weights = _density(frequencies_Hz, inputs, real_m2_Hz, imag_m2_Hz, subdivisions)
    coverage, gains, reference = {}, [], []
    for channel in inputs:
        if set(channel)-{"delay_s", "reference_transfer"} != {"name", "transfer"}:
            raise ValueError("each input requires name, transfer and optional delay_s, reference_transfer")
        name = channel["name"]
        h, brackets = _sample(channel["transfer"], 5, hz, f"{name} transfer")
        delay = float(_array(channel.get("delay_s", 0.), (), "delay_s"))
        phase = np.exp(-2j*np.pi*hz[:, None]*delay)
        gains.append(h*phase)
        coverage[name] = dict(transfer_brackets_Hz=brackets, delay_s=delay)
        if "reference_transfer" in channel:
            ref, bounds = _sample(channel["reference_transfer"], 5, hz, f"{name} reference_transfer")
            coverage[name]["reference_brackets_Hz"] = bounds
            reference.append(ref*phase)
    if reference and len(reference) != len(inputs):
        raise ValueError("provide reference_transfer for all inputs or none")

    def evaluate(transfer):
        values = _covariance(windows, baseline, hz, weights, transfer @ factor,
                             coverage, subdivisions, bands_Hz=bands_Hz, sampling=sampling)
        if segment_record is not None:
            from .sensor_spectrum import influence
            values["segment_influence"] = influence(segment_record, coverage, transfer, windows, baseline)
        return values

    predicted = np.stack(gains, axis=2)
    result = evaluate(predicted)
    if reference:
        ref = np.stack(reference, axis=2)
        result["reference"] = evaluate(ref)
        result["difference"] = evaluate(predicted-ref)
    return result


def _band_weights(hz, low, high):
    """Integrate the linear interpolant of spectral moments on a clipped band."""
    left, right = hz[:-1], hz[1:]
    start = np.clip(low, left, right)
    end = np.clip(high, left, right)
    width = end-start
    # Integrate both basis functions directly even for a narrow band at a knot.
    a = .5*((right-start)+(right-end))/(right-left)
    b = .5*((start-left)+(end-left))/(right-left)
    return np.r_[width*a, 0]+np.r_[0, width*b]


def _coherence(weights, near, far):
    """One-sided complex band moment of near times conjugate far, by window."""
    def norm(x):
        return np.sqrt(weights @ np.sum(abs(x)**2, axis=-1))

    a, b = norm(near), norm(far)
    cross = weights @ np.sum(near * far.conj(), axis=-1)
    # Integrate the difference directly to preserve near-perfect cancellation.
    difference = norm(near-far)
    rows = []
    for x, y, z, d in zip(a, b, cross, difference):
        c = z/x/y if x and y else None
        rows.append(dict(near_rms_m=float(x), far_rms_m=float(y),
                         difference_rms_m=float(d), cross_real_m2=float(z.real),
                         cross_imag_m2=float(z.imag),
                         correlation=None if c is None else float(np.clip(c.real, -1., 1.)),
                         coherence_squared=None if c is None else float(min(1., abs(c)**2)),
                         phase_rad=float(np.angle(z)) if c is not None and z else None))
    return rows


def _bands(hz, filtered, bands_Hz, near, far):
    bands = np.asarray(bands_Hz, float)
    if (bands.ndim != 2 or bands.shape[1] != 2 or not len(bands)
            or not np.isfinite(bands).all() or np.any(bands[:, 0] >= bands[:, 1])
            or np.any(bands[:, 0] < hz[0]) or np.any(bands[:, 1] > hz[-1])):
        raise ValueError("bands_Hz requires low < high pairs within spectral coverage")

    def moment(lo, hi):
        weights = _band_weights(hz, lo, hi)
        return np.einsum("f,fik,fjk->ij", weights, filtered, filtered.conj()).real

    rows = []
    for low, high in bands:
        inside = moment(low, high)
        below, above = moment(hz[0], low), moment(high, hz[-1])
        rows.append(dict(band_Hz=[float(low), float(high)],
                         probes=_coherence(_band_weights(hz, low, high), near, far),
                         linear_covariance_rad2=inside.tolist(),
                         below_covariance_rad2=below.tolist(), above_covariance_rad2=above.tolist(),
                         linear_rms_rad=np.sqrt(inside.diagonal()).tolist()))
    return rows


def _sampled(hz, weights, response, filt, baseline, *, sample_rate_Hz, lag_samples,
             lowpass_Hz=None, average_counts=None, jitter_std_s=None):
    """Repeat each exposure train and audit power above the output Nyquist rate."""
    rate = float(_array(sample_rate_Hz, (), "sample_rate_Hz"))
    if rate <= 0 or not isinstance(lag_samples, list) or not lag_samples or any(
            type(j) is not int for j in lag_samples):
        raise ValueError("use positive sample_rate_Hz and a list of integer lag_samples")
    if lowpass_Hz is not None:
        cutoff = _array(lowpass_Hz, (2,), "lowpass_Hz")
        if np.any(cutoff <= 0):
            raise ValueError("use positive near and far lowpass_Hz")
        response = response/(1+1j*hz[:, None, None]/cutoff[None, :, None])
    near = filt[:, :, 0, None]*response[:, None, 0, :]/baseline
    far = filt[:, :, 1, None]*response[:, None, 1, :]/baseline
    angle = near-far
    residual = []
    extra = {}
    if jitter_std_s is not None:
        sigma = _array(jitter_std_s, (3,), "jitter_std_s")
        if np.any(sigma < 0):
            raise ValueError("nonnegative common, near and far trigger deviations required")
        # Independent Gaussian offsets on each repeat. Separate the conditional
        # mean and the within-trigger variance to avoid common-mode cancellation.
        variance = (2*np.pi*hz[None, :, None, None]*sigma[:, None, None, None])**2
        common, left, right = np.exp(-.5*variance)
        dc, dl, dr = np.sqrt(-np.expm1(-variance))
        paired = left*near-right*far
        angle = common*paired
        residual = [dc*paired, dl*near, dr*far]
        extra["jitter_std_s"] = sigma.tolist()

    def powers(values):
        return weights[:, None]*np.sum(abs(values)**2, axis=2)

    coherent = powers(angle)
    white = sum(map(powers, residual), np.zeros_like(coherent))
    bins = coherent+white
    if residual:
        extra["uncorrelated_rms_rad"] = np.sqrt(white.sum(axis=0)).tolist()
    # Keep the sign for lagged cross-window covariance, even on the folded side.
    folded = np.remainder(hz, rate)
    folded = np.where(folded > .5*rate, folded-rate, folded)
    cov = []
    for j in lag_samples:
        phase = np.exp(2j*np.pi*j*(folded/rate))
        matrix = np.einsum("f,fik,fjk->ij", weights*phase, angle, angle.conj()).real
        if j == 0:
            for part in residual:
                matrix += np.einsum("f,fik,fjk->ij", weights, part, part.conj()).real
        cov.append(matrix.tolist())
    high = hz > rate/2
    if average_counts is not None:
        if (not isinstance(average_counts, list) or not average_counts or
                any(type(m) is not int or m <= 0 for m in average_counts)):
            raise ValueError("average_counts needs positive integer block lengths")
        rows = []
        q = folded/rate
        for m in average_counts:
            # The rectangular mean has unit gain at every multiple of the sample rate.
            # Reduce the sine argument before evaluation to preserve exact zeros.
            cycles = m*q
            sine = np.sin(np.pi*(cycles-np.rint(cycles)))
            gain = np.divide(sine, m*np.sin(np.pi*q), out=np.ones_like(q), where=q != 0.)
            mean = coherent*gain[:, None]**2
            allan = mean*(2*sine[:, None]**2)+white/m
            mean += white/m
            rows.append(dict(samples=m, duration_s=m/rate,
                             mean_rms_rad=np.sqrt(mean.sum(axis=0)).tolist(),
                             above_nyquist_mean_rms_rad=np.sqrt(mean[high].sum(axis=0)).tolist(),
                             allan_deviation_rad=np.sqrt(allan.sum(axis=0)).tolist()))
        extra["averages"] = rows
    return dict(**extra, sample_rate_Hz=rate, lowpass_Hz=lowpass_Hz, lag_samples=lag_samples,
                signed_folded_Hz=folded.tolist(), lag_covariance_rad2=cov,
                linear_rms_rad=np.sqrt(bins.sum(axis=0)).tolist(),
                above_nyquist_rms_rad=np.sqrt(bins[high].sum(axis=0)).tolist(),
                in_band_rms_rad=np.sqrt(bins[~high].sum(axis=0)).tolist())


def _covariance(windows, baseline, hz, weights, response, coverage, subdivisions, rigid=None, bands_Hz=None, sampling=None):
    if (windows.ndim != 2 or windows.shape[1] != 4 or not len(windows)
            or not np.isfinite(windows).all() or np.any(windows[:, 1::2] <= windows[:, ::2])):
        raise ValueError("finite windows_s require four columns with start < stop")
    probes = response @ response.conj().transpose(0, 2, 1)
    # Positive-frequency convention exp(+i wt). Keep the phase of each window.
    start, stop = windows[:, ::2], windows[:, 1::2]
    f = hz[:, None, None]
    filt = np.sinc(f*(stop-start))*np.exp(1j*np.pi*f*(start+stop))

    def apply_filter(values):
        return (filt[:, :, 0, None]*values[:, None, 0, :]
                - filt[:, :, 1, None]*values[:, None, 1, :])/baseline

    filtered = apply_filter(response)
    covariance = np.einsum("f,fik,fjk->ij", weights, filtered, filtered.conj()).real
    density = (abs(filtered)**2).sum(axis=2)
    rows = [dict(window_s=window.tolist(), linear_rms_rad=float(np.sqrt(covariance[i, i])),
                 linear_psd_rad2_Hz=density[:, i].tolist()) for i, window in enumerate(windows)]
    result = dict(exposures=rows, linear_covariance_rad2=covariance.tolist(),
                cross_spectrum=dict(frequencies_Hz=hz.tolist(), coverage=coverage,
                                    probe_real_m2_Hz=probes.real.tolist(),
                                    probe_imag_m2_Hz=probes.imag.tolist(),
                                    weights_Hz=weights.tolist()))
    if sampling is not None:
        result["sampling"] = _sampled(hz, weights, response, filt, baseline, **sampling)
    if bands_Hz is not None:
        near = filt[:, :, 0, None]*response[:, None, 0, :]
        far = filt[:, :, 1, None]*response[:, None, 1, :]
        result["bands"] = _bands(hz, filtered, bands_Hz, near, far)
    if rigid is not None:
        rigid_part = apply_filter(rigid)
        residual = apply_filter(response-rigid)
        def moment(a, b):
            return np.einsum("f,fik,fjk->ij", weights, a, b.conj()).real.tolist()
        result["motion"] = dict(rigid_rad2=moment(rigid_part, rigid_part),
                                residual_rad2=moment(residual, residual),
                                rigid_residual_rad2=moment(rigid_part, residual))
    if subdivisions > 1:
        levels = []
        stride = subdivisions
        while stride:
            grid = hz[::stride]
            values = filtered[::stride]
            cov = np.einsum("f,fik,fjk->ij", _weights(grid), values, values.conj()).real
            rms = np.sqrt(np.diag(cov))
            row = dict(subdivisions=subdivisions//stride, samples=len(grid),
                       max_step_Hz=float(np.diff(grid).max()), linear_rms_rad=rms.tolist(),
                       linear_covariance_rad2=cov.tolist())
            if levels:
                row["delta_rms_rad"] = (rms-levels[-1]["linear_rms_rad"]).tolist()
                row["delta_covariance_rad2"] = (cov-levels[-1]["linear_covariance_rad2"]).tolist()
            levels.append(row)
            stride //= 2
        result["quadrature"] = levels
    return result


def solve(*, frame, source, baseline_m, windows_s, near=None, far=None, spectrum=None,
          cross_spectrum=None):
    """Each row contains near open/close and far open/close times in seconds."""
    if not all(isinstance(s, str) and s.strip() for s in (frame, source)):
        raise ValueError("name the common frame and data source")
    baseline = float(_array(baseline_m, (), "baseline_m"))
    if baseline <= 0:
        raise ValueError("baseline_m must be positive")
    windows = np.asarray(windows_s, float)
    if windows.ndim != 2 or windows.shape[1] != 4 or not len(windows):
        raise ValueError("windows_s needs rows of four shutter times")
    if cross_spectrum is not None:
        if any(x is not None for x in (near, far, spectrum)):
            raise ValueError("choose cross_spectrum alone for random inputs")
        from .sensor_spectrum import expand
        spectral, extra = expand(cross_spectrum)
        return dict(frame=frame, source=source, baseline_m=baseline,
                    **_random(windows, baseline, **spectral), **extra)
    extra = {}
    if spectrum is not None:
        if near is not None or far is not None:
            raise ValueError("choose spectrum or near and far channels to avoid duplicate motion")
        result = synthesize(**spectrum)
        near, far = dict(tones=result["near_tones"]), dict(tones=result["far_tones"])
        extra["spectrum"] = result
    if not isinstance(near, dict) or not isinstance(far, dict):
        raise ValueError("provide both near and far channels or a spectrum")
    rows = []
    for window in windows:
        a = _average(window[:2], **near)
        b = _average(window[2:], **far)
        rows.append(dict(window_s=window.tolist(), near_m=a, far_m=b,
                         difference_m=a-b, reading_rad=math.atan2(a-b, baseline)))
    return dict(frame=frame, source=source, baseline_m=baseline, exposures=rows, **extra)
