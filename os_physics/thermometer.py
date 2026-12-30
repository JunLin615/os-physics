"""Passive first-order thermometer driven by a piecewise linear surface trace."""
import math

import numpy as np


def _segment(state, left, right, duration, tau):
    """Return end and time mean, avoiding cancellation for short intervals."""
    if tau == 0:
        return right, .5*left+.5*right
    x = float(duration)/float(tau)
    if math.isinf(x):
        return right, .5*left+.5*right
    gain = -math.expm1(-x)
    if x < .01:
        ramp = x*(1/2+x*(-1/6+x*(1/24+x*(-1/120+x/720))))
        average = x*(1/6+x*(-1/24+x*(1/120+x*(-1/720+x/5040))))
    else:
        ramp = 1-gain/x
        average = .5-ramp/x
    return (state+(left-state)*gain+(right-left)*ramp,
            state+(left-state)*ramp+(right-left)*average)


def readout(times_s, history_K, *, source, tau_s, windows_s, initial_K=None):
    """Filter temperature once, then integrate arbitrary in-range windows."""
    def number(v):
        return type(v) in (float, int) and math.isfinite(v)

    t, temp = np.asarray(times_s), np.asarray(history_K)
    if (t.ndim != 1 or len(t) < 2 or temp.shape != t.shape
            or any(a.dtype.kind not in "iuf" or not np.isfinite(a).all() for a in (t, temp))
            or np.any(t[1:] <= t[:-1]) or np.any(temp <= 0)):
        raise ValueError("give increasing times and matching positive temperatures")
    if (not isinstance(source, str) or not source.strip() or not number(tau_s) or tau_s < 0
            or initial_K is not None and (not number(initial_K) or initial_K <= 0 or tau_s == 0)):
        raise ValueError("give source, nonnegative tau_s and positive initial_K only for lag")
    if (not isinstance(windows_s, list) or not windows_s or any(
            not isinstance(w, list) or len(w) != 2 or not all(map(number, w))
            or not t[0] <= w[0] < w[1] <= t[-1] for w in windows_s)):
        raise ValueError("windows_s requires increasing pairs inside the trace")
    return _integrate(t.astype(float), temp.astype(float), tau_s, windows_s, initial_K, source)


def _integrate(t, temp, tau_s, windows_s, initial_K, source):
    """Known valid trace or signed difference on the same clock."""

    state = [float(temp[0]) if initial_K is None else initial_K]
    for i, dt in enumerate(np.diff(t)):
        end, _ = _segment(state[-1], temp[i], temp[i+1], dt, tau_s)
        state.append(float(end))

    rows = []
    for start, stop in windows_s:
        first = int(np.searchsorted(t, start, side="right"))-1
        last = int(np.searchsorted(t, stop))
        grid = np.r_[start, t[first+1:last], stop]
        surface = np.interp(grid, t, temp)
        value, _ = _segment(state[first], temp[first], surface[0], start-t[first], tau_s)
        readings = []
        for j, dt in enumerate(np.diff(grid)):
            value, mean = _segment(value, surface[j], surface[j+1], dt, tau_s)
            readings.append(mean*(dt/(stop-start)))
        rows.append(dict(start_s=start, end_s=stop, mean_K=math.fsum(readings)))
    return dict(source=source, tau_s=tau_s, history_K=state, windows=rows)
