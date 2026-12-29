"""Calibrate local displacement recordings and integrate piecewise linear samples."""
import csv
import io

import numpy as np


def _trace(windows, *, source, csv_text, time_column, value_column, raw_unit, seconds_per_tick,
           clock_offset_s, zero_raw, m_per_unit, max_gap_s=None, uncertainty=None):
    if (not all(isinstance(s, str) and s.strip() for s in
                (source, csv_text, time_column, value_column, raw_unit))
            or time_column == value_column):
        raise ValueError("name source, raw_unit, csv_text and distinct time and value columns")
    if (any(type(x) not in (float, int) or not np.isfinite(x)
            for x in (seconds_per_tick, clock_offset_s, zero_raw, m_per_unit))
            or seconds_per_tick <= 0 or m_per_unit == 0):
        raise ValueError("use finite calibration, positive seconds_per_tick and nonzero m_per_unit")
    if max_gap_s is not None and (type(max_gap_s) not in (float, int) or not 0 < max_gap_s < np.inf):
        raise ValueError("max_gap_s must be positive and finite")
    try:
        header, *rows = csv.reader(io.StringIO(csv_text.lstrip("\ufeff")), strict=True)
        i, j = header.index(time_column), header.index(value_column)
        if (len(set(header)) != len(header) or len(rows) < 2
                or any(len(r) != len(header) for r in rows)):
            raise ValueError
        raw = np.asarray([[r[i], r[j]] for r in rows], float)
    except (csv.Error, ValueError) as exc:
        raise ValueError("CSV needs named unique columns and at least two complete numeric samples") from exc
    t = raw[:, 0]*seconds_per_tick + clock_offset_s
    z = (raw[:, 1]-zero_raw)*m_per_unit
    if not np.isfinite([t, z]).all() or np.any(np.diff(t) <= 0.):
        raise ValueError("use finite samples and increasing calibrated timestamps")
    means, gaps = [], []
    if uncertainty is not None:
        from scipy.sparse import csr_matrix
        keys = ("sample_std_raw", "zero_std_raw", "relative_gain_std", "clock_std_s")
        if (not isinstance(uncertainty, dict) or not uncertainty or not uncertainty.keys() <= set(keys)
                or any(type(x) not in (int, float) or not 0 <= x < np.inf for x in uncertainty.values())):
            raise ValueError(f"provide nonnegative standard deviations from {keys}")
        sigma, zero, gain, clock = [uncertainty.get(key, 0.) for key in keys]
        indices, values, pointers, derivative = [], [], [0], []
    for a, b in windows:
        if a < t[0] or b > t[-1]:
            raise ValueError("extend sample coverage to all windows")
        first = np.searchsorted(t, a, side="right")-1
        last = np.searchsorted(t, b)
        gap = float(np.diff(raw[first:last+1, 0]).max()*seconds_per_tick)
        if max_gap_s is not None and gap > max_gap_s:
            raise ValueError("interpolating across an interval beyond max_gap_s")
        knots = np.r_[a, t[first+1:last], b]
        y = np.interp(knots, t[first:last+1], z[first:last+1])
        means.append(float(np.diff(knots) @ (.5*y[:-1]+.5*y[1:])/(b-a)))
        gaps.append(gap)
        if uncertainty is not None:
            # Each partial segment contributes to two original sample values.
            left = t[first:last]
            du = np.diff(t[first:last+1])
            mid = .5*((knots[:-1]-left)+(knots[1:]-left))/du
            width = np.diff(knots)/(b-a)
            weights = np.r_[width*(1-mid), 0]+np.r_[0, width*mid]
            indices.extend(range(first, last+1))
            values.extend(weights)
            pointers.append(len(indices))
            derivative.append((y[0]-y[-1])/(b-a))
    extra = {}
    if uncertainty is not None:
        W = csr_matrix((values, indices, pointers), shape=(len(windows), len(t)))
        systematic = np.column_stack((np.full(len(means), -m_per_unit*zero),
                                      np.asarray(means)*gain, np.asarray(derivative)*clock))
        cov = (m_per_unit*sigma)**2*(W @ W.T).toarray() + systematic @ systematic.T
        extra.update(clock_sensitivity_m_s=derivative, covariance_m2=cov.tolist())
    return dict(source=source, raw_unit=raw_unit, samples=len(t), coverage_s=[float(t[0]), float(t[-1])],
                seconds_per_tick=seconds_per_tick, clock_offset_s=clock_offset_s, zero_raw=zero_raw,
                m_per_unit=m_per_unit, window_max_gap_s=gaps, readings_m=means, **extra)


def reduce_logs(windows_s, logs):
    """Return calibrated window means and coverage diagnostics by sensor name."""
    windows = np.asarray(windows_s, float)
    if (windows.ndim != 2 or windows.shape[1] != 2 or not len(windows)
            or not np.isfinite(windows).all() or np.any(windows[:, 1] <= windows[:, 0])):
        raise ValueError("windows_s needs finite start < stop pairs")
    if not isinstance(logs, dict) or not logs:
        raise ValueError("provide named sensor logs")
    result = {}
    for channel, spec in logs.items():
        try:
            result[channel] = _trace(windows, **spec)
        except (ValueError, TypeError) as exc:
            raise ValueError(f"sensor {channel}: {exc}") from exc
    return result
