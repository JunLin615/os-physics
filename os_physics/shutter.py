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


def solve(*, frame, source, baseline_m, near, far, windows_s):
    """Each row contains near open/close and far open/close times in seconds."""
    if not all(isinstance(s, str) and s.strip() for s in (frame, source)):
        raise ValueError("name the common frame and data source")
    baseline = float(_array(baseline_m, (), "baseline_m"))
    if baseline <= 0:
        raise ValueError("baseline_m must be positive")
    windows = np.asarray(windows_s, float)
    if windows.ndim != 2 or windows.shape[1] != 4 or not len(windows):
        raise ValueError("windows_s needs rows of four shutter times")
    rows = []
    for window in windows:
        a = _average(window[:2], **near)
        b = _average(window[2:], **far)
        rows.append(dict(window_s=window.tolist(), near_m=a, far_m=b,
                         difference_m=a-b, reading_rad=math.atan2(a-b, baseline)))
    return dict(frame=frame, source=source, baseline_m=baseline, exposures=rows)
