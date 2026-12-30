"""Calibrate local displacement recordings and integrate piecewise linear samples."""
import csv
import io

import numpy as np


def _samples(*, source, csv_text, time_column, value_column, raw_unit, seconds_per_tick,
             clock_offset_s, zero_raw, scale, max_gap_s):
    if (not all(isinstance(s, str) and s.strip() for s in
                (source, csv_text, time_column, value_column, raw_unit))
            or time_column == value_column):
        raise ValueError("name source, raw_unit, csv_text and distinct time and value columns")
    if (any(type(x) not in (float, int) or not np.isfinite(x)
            for x in (seconds_per_tick, clock_offset_s, zero_raw, scale))
            or seconds_per_tick <= 0 or scale == 0):
        raise ValueError("use finite calibration, positive seconds_per_tick and nonzero scale")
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
    z = (raw[:, 1]-zero_raw)*scale
    if not np.isfinite([t, z]).all() or np.any(np.diff(t) <= 0.):
        raise ValueError("use finite samples and increasing calibrated timestamps")
    return raw, t, z


def _trace(windows, *, source, csv_text, time_column, value_column, raw_unit, seconds_per_tick,
           clock_offset_s, zero_raw, m_per_unit, max_gap_s=None, uncertainty=None):
    raw, t, z = _samples(source=source, csv_text=csv_text, time_column=time_column,
                         value_column=value_column, raw_unit=raw_unit, seconds_per_tick=seconds_per_tick,
                         clock_offset_s=clock_offset_s, zero_raw=zero_raw, scale=m_per_unit,
                         max_gap_s=max_gap_s)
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
    factor = None
    extra = {}
    if uncertainty is not None:
        W = csr_matrix((values, indices, pointers), shape=(len(windows), len(t)))
        systematic = np.column_stack((np.full(len(means), -m_per_unit*zero),
                                      np.asarray(means)*gain, np.asarray(derivative)*clock))
        from scipy.sparse import hstack
        factor = hstack((W*(m_per_unit*sigma), csr_matrix(systematic)), format="csr")
        cov = (m_per_unit*sigma)**2*(W @ W.T).toarray() + systematic @ systematic.T
        extra.update(clock_sensitivity_m_s=derivative, covariance_m2=cov.tolist())
    return dict(source=source, raw_unit=raw_unit, samples=len(t), coverage_s=[float(t[0]), float(t[-1])],
                seconds_per_tick=seconds_per_tick, clock_offset_s=clock_offset_s, zero_raw=zero_raw,
                m_per_unit=m_per_unit, window_max_gap_s=gaps, readings_m=means, **extra), factor


def reduce_logs(windows_s, logs):
    """Return calibrated window means and coverage diagnostics by sensor name."""
    return _reduce_logs(windows_s, logs)[0]


def _reduce_logs(windows_s, logs):
    """Retain independent sample and calibration responses for propagation."""
    factors = {}
    windows = np.asarray(windows_s, float)
    if (windows.ndim != 2 or windows.shape[1] != 2 or not len(windows)
            or not np.isfinite(windows).all() or np.any(windows[:, 1] <= windows[:, 0])):
        raise ValueError("windows_s needs finite start < stop pairs")
    if not isinstance(logs, dict) or not logs:
        raise ValueError("provide named sensor logs")
    result = {}
    for channel, spec in logs.items():
        try:
            result[channel], factor = _trace(windows, **spec)
            if factor is not None:
                factors[channel] = factor
        except (ValueError, TypeError) as exc:
            raise ValueError(f"sensor {channel}: {exc}") from exc
    return result, factors


def acceleration_drive(times_s, logs, count):
    """Superpose calibrated scalar histories, retaining every in-range sample knot."""
    from .frame import _array
    grid = np.asarray(times_s, float)
    if (grid.ndim != 1 or len(grid) < 2 or grid[0] != 0 or not np.isfinite(grid).all()
            or np.any(np.diff(grid) <= 0) or type(count) is not int or count <= 0):
        raise ValueError("provide increasing times_s starting at zero and positive support count")
    if not isinstance(logs, dict) or not logs:
        raise ValueError("provide named acceleration_logs")
    traces, report = [], {}
    for name, row in logs.items():
        if not isinstance(name, str) or not name.strip() or not isinstance(row, dict):
            raise ValueError("name each acceleration log")
        spec = row.copy()
        try:
            gain = spec.pop("m_s2_per_unit")
            limit = spec.pop("max_gap_s", None)
            pattern = _array(spec.pop("pattern"), (count,), "pattern")
            raw, t, a = _samples(scale=gain, max_gap_s=limit, **spec)
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"acceleration log {name}: {exc}") from exc
        if t[0] > 0 or t[-1] < grid[-1]:
            raise ValueError(f"extend {name} coverage over the integration interval")
        first = np.searchsorted(t, 0., side="right")-1
        last = np.searchsorted(t, grid[-1])
        gap = float(np.diff(raw[first:last+1, 0]).max()*spec["seconds_per_tick"])
        if limit is not None and gap > limit:
            raise ValueError(f"{name} sample interval exceeds max_gap_s")
        grid = np.union1d(grid, t[first+1:last])
        traces.append((t, a, pattern))
        spec.pop("csv_text")
        report[name] = dict(**spec, coverage_s=[float(t[0]), float(t[-1])],
                            samples=len(t), max_sample_gap_s=gap, m_s2_per_unit=gain)
    drive = np.zeros((len(grid), count))
    for t, a, pattern in traces:
        drive += np.outer(np.interp(grid, t, a), pattern)
    dt = np.diff(grid)
    impulse = dt @ (.5*drive[:-1] + .5*drive[1:])
    # Exact trapezoid error in position for a linear acceleration segment.
    error = dt**2 @ np.diff(drive, axis=0)/12
    return dict(times_s=grid.tolist(), support_m_s2=drive.tolist(), logs=report,
                velocity_change_m_s=impulse.tolist(), anchor_integration_error_m=error.tolist())
