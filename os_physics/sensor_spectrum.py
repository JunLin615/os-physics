"""Estimate a one-sided displacement cross spectrum on synchronous sensor channels."""
import numpy as np


def _conversion(grid, band):
    bounds = np.asarray(band, float)
    if bounds.shape != (2,) or not 0 < bounds[0] <= bounds[1] <= grid[-1]:
        raise ValueError("integration_band_Hz needs 0 < low <= high <= Nyquist")
    keep = (grid >= bounds[0]) & (grid <= bounds[1])
    if not np.any(keep):
        raise ValueError("integration_band_Hz must include an FFT bin")
    factor = np.zeros_like(grid)
    factor[keep] = -1/(2*np.pi*grid[keep])**2
    return factor


def estimate(*, source, dt_s, displacement_m=None, acceleration_m_s2=None, integration_band_Hz=None,
             segment_samples, overlap_samples, window, remove_mean):
    """Average windowed FFT outer products, using X_i conjugate(X_j)."""
    if (not isinstance(source, str) or not source.strip() or type(dt_s) not in (float, int)
            or not 0 < dt_s < np.inf):
        raise ValueError("name the source and provide a finite positive dt_s")
    accel = acceleration_m_s2 is not None
    if accel == (displacement_m is not None) or accel != (integration_band_Hz is not None):
        raise ValueError("give displacement_m alone or acceleration_m_s2 with integration_band_Hz")
    channels = acceleration_m_s2 if accel else displacement_m
    if not isinstance(channels, dict) or not channels:
        raise ValueError("provide named synchronous records")
    x = np.asarray(list(channels.values()), float)
    n = segment_samples
    if (x.ndim != 2 or not np.isfinite(x).all() or type(n) is not int
            or n < 2 or n % 2 or n > x.shape[1] or type(overlap_samples) is not int
            or not 0 <= overlap_samples < n):
        raise ValueError("use equal finite records, even segment_samples and smaller nonnegative overlap_samples")
    if window not in ("boxcar", "hann") or type(remove_mean) is not bool:
        raise ValueError("choose boxcar or periodic hann and boolean remove_mean")
    taper = np.ones(n) if window == "boxcar" else np.hanning(n+1)[:-1]
    norm = taper @ taper
    grid = np.fft.rfftfreq(n, dt_s)
    density = np.zeros((len(grid), len(x), len(x)), complex)
    power = np.zeros(len(x))
    starts = range(0, x.shape[1]-n+1, n-overlap_samples)
    for start in starts:
        data = x[:, start:start+n]
        if remove_mean:
            data = data - data.mean(axis=1, keepdims=True)
        values = data*taper
        power += np.sum(values**2, axis=1)
        y = np.fft.rfft(values).T
        density += y[:, :, None]*y[:, None, :].conj()
    power /= norm*len(starts)
    density = .5*(density + density.conj().transpose(0, 2, 1))
    density *= dt_s/(norm*len(starts))
    density[1:-1] *= 2
    extra = {}
    if accel:
        factor = _conversion(grid, integration_band_Hz)
        bins = np.diagonal(density, axis1=1, axis2=2).real*grid[1]
        extra.update(integration_band_Hz=list(integration_band_Hz),
                     retained_bins_Hz=grid[factor != 0].tolist(),
                     windowed_mean_square_m2_s4=power.tolist(),
                     retained_mean_square_m2_s4=bins[factor != 0].sum(axis=0).tolist(),
                     excluded_mean_square_m2_s4=bins[factor == 0].sum(axis=0).tolist())
        density *= factor[:, None, None]**2
    else:
        extra["windowed_mean_square_m2"] = power.tolist()
    integrated = np.diagonal(density, axis1=1, axis2=2).real.sum(axis=0)*grid[1]
    return dict(**extra, source=source, channels=list(channels), window=window, remove_mean=remove_mean,
                dt_s=dt_s, segment_samples=n, overlap_samples=overlap_samples, segments=len(starts),
                unused_tail_samples=x.shape[1]-starts[-1]-n, bin_width_Hz=float(grid[1]),
                frequencies_Hz=grid.tolist(), real_m2_Hz=density.real.tolist(),
                imag_m2_Hz=density.imag.tolist(),
                spectral_mean_square_m2=integrated.tolist())


def expand(spec):
    """Translate bin powers into densities compatible with trapezoidal response integration."""
    if "segment_record" in spec:
        raise ValueError("request segment_influence in the record")
    if "record" not in spec:
        return spec, {}
    if {"frequencies_Hz", "real_m2_Hz", "imag_m2_Hz"}.intersection(spec) or spec.get("subdivisions", 1) != 1:
        raise ValueError("use record without spectral arrays or frequency subdivision")
    record = dict(spec["record"])
    diagnostic = record.pop("segment_influence", False)
    if type(diagnostic) is not bool:
        raise ValueError("segment_influence must be boolean")
    result = estimate(**record)
    names = [row["name"] for row in spec["inputs"]]
    if set(names) != set(result["channels"]) or len(names) != len(set(names)):
        raise ValueError("match each input name to one sensor record")
    ids = [result["channels"].index(name) for name in names]
    expanded = dict(spec)
    del expanded["record"]
    if diagnostic:
        expanded["segment_record"] = record
    expanded["frequencies_Hz"] = result["frequencies_Hz"]
    for key in ("real_m2_Hz", "imag_m2_Hz"):
        values = np.array(result[key])[:, ids][:, :, ids]
        # DC and Nyquist each occupy a full FFT bin but have half a trapezoid weight.
        values[[0, -1]] *= 2
        expanded[key] = values.tolist()
    return expanded, dict(record_spectrum=result)


def influence(record, names, transfer, windows, baseline):
    """Recompute response power of each segment, holding structural transfer fixed."""
    channels = record.get("acceleration_m_s2") or record["displacement_m"]
    x = np.array([channels[key] for key in names], float)
    n = record["segment_samples"]
    grid = np.fft.rfftfreq(n, record["dt_s"])
    taper = np.hanning(n+1)[:-1] if record["window"] == "hann" else np.ones(n)
    scale = np.ones_like(grid)/(n*(taper @ taper))
    scale[1:-1] *= 2
    if record.get("acceleration_m_s2") is not None:
        scale *= _conversion(grid, record["integration_band_Hz"])**2
    a, b = windows[:, ::2], windows[:, 1::2]
    f = grid[:, None, None]
    shutter = np.sinc(f*(b-a))*np.exp(1j*np.pi*f*(a+b))
    rows = []
    starts = range(0, x.shape[1]-n+1, n-record["overlap_samples"])
    for start in starts:
        block = x[:, start:start+n]
        if record["remove_mean"]:
            block = block-block.mean(axis=1, keepdims=True)
        lines = np.fft.rfft(block*taper).T
        sensor = np.einsum("fki,fi->fk", transfer, lines)
        values = shutter*sensor[:, None, :]
        diff = (values[:, :, 0]-values[:, :, 1])/baseline
        rows.append(scale @ abs(diff)**2)
    power = np.array(rows)
    result = dict(start_sample=list(starts), linear_rms_rad=np.sqrt(power).tolist(),
                  leave_one_out_rms_rad=None, pooled_rms_rad=np.sqrt(power.mean(axis=0)).tolist())
    if len(rows) > 1:
        # Prefix and suffix sums retain small powers after omitting a dominant segment.
        left = np.cumsum(power, axis=0)
        right = np.cumsum(power[::-1], axis=0)[::-1]
        remainder = np.zeros_like(power)
        remainder[1:] += left[:-1]
        remainder[:-1] += right[1:]
        result["leave_one_out_rms_rad"] = np.sqrt(remainder/(len(rows)-1)).tolist()
    return result
