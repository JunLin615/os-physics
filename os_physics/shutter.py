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


def solve(*, frame, source, baseline_m, windows_s, near=None, far=None, spectrum=None):
    """Each row contains near open/close and far open/close times in seconds."""
    if not all(isinstance(s, str) and s.strip() for s in (frame, source)):
        raise ValueError("name the common frame and data source")
    baseline = float(_array(baseline_m, (), "baseline_m"))
    if baseline <= 0:
        raise ValueError("baseline_m must be positive")
    windows = np.asarray(windows_s, float)
    if windows.ndim != 2 or windows.shape[1] != 4 or not len(windows):
        raise ValueError("windows_s needs rows of four shutter times")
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
