"""Estimate a one-sided displacement cross spectrum on synchronous sensor channels."""
import numpy as np


def estimate(*, source, dt_s, displacement_m, segment_samples, overlap_samples,
             window, remove_mean):
    """Average windowed FFT outer products, using X_i conjugate(X_j)."""
    if (not isinstance(source, str) or not source.strip() or type(dt_s) not in (float, int)
            or not 0 < dt_s < np.inf):
        raise ValueError("name the source and provide a finite positive dt_s")
    if not isinstance(displacement_m, dict) or not displacement_m:
        raise ValueError("provide named synchronous displacement_m arrays")
    x = np.asarray(list(displacement_m.values()), float)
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
    integrated = np.diagonal(density, axis1=1, axis2=2).real.sum(axis=0)*grid[1]
    return dict(source=source, channels=list(displacement_m), window=window, remove_mean=remove_mean,
                dt_s=dt_s, segment_samples=n, overlap_samples=overlap_samples, segments=len(starts),
                unused_tail_samples=x.shape[1]-starts[-1]-n, bin_width_Hz=float(grid[1]),
                frequencies_Hz=grid.tolist(), real_m2_Hz=density.real.tolist(),
                imag_m2_Hz=density.imag.tolist(), windowed_mean_square_m2=power.tolist(),
                spectral_mean_square_m2=integrated.tolist())


def expand(spec):
    """Translate bin powers into densities compatible with trapezoidal response integration."""
    if "record" not in spec:
        return spec, {}
    if {"frequencies_Hz", "real_m2_Hz", "imag_m2_Hz"}.intersection(spec) or spec.get("subdivisions", 1) != 1:
        raise ValueError("use record without spectral arrays or frequency subdivision")
    result = estimate(**spec["record"])
    names = [row["name"] for row in spec["inputs"]]
    if set(names) != set(result["channels"]) or len(names) != len(set(names)):
        raise ValueError("match each input name to one displacement_m record")
    ids = [result["channels"].index(name) for name in names]
    expanded = dict(spec)
    del expanded["record"]
    expanded["frequencies_Hz"] = result["frequencies_Hz"]
    for key in ("real_m2_Hz", "imag_m2_Hz"):
        values = np.array(result[key])[:, ids][:, :, ids]
        # DC and Nyquist each occupy a full FFT bin but have half a trapezoid weight.
        values[[0, -1]] *= 2
        expanded[key] = values.tolist()
    return expanded, dict(record_spectrum=result)
