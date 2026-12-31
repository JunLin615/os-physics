"""Synchronize independent counters and register tracker samples to a bench."""
from bisect import bisect_right
from math import isfinite

import numpy as np

from .holdout import specimen_motion


def _seconds(stream):
    ticks, seconds = zip(*stream["sync"])
    raw = stream["ticks"]
    if (len(ticks) < 2 or not raw or any(type(t) is not int for t in (*ticks, *raw))
            or not all(map(isfinite, seconds)) or raw[0] < ticks[0] or raw[-1] > ticks[-1]
            or any(a >= b for seq in (ticks, seconds, raw) for a,b in zip(seq, seq[1:]))):
        raise ValueError("give increasing integer ticks bracketed by increasing sync pairs")
    times = []
    for tick in raw:
        i = bisect_right(ticks, tick)-1
        t = seconds[i]
        if tick != ticks[i]:
            # Subtract as integers before converting even for nanosecond epochs.
            t += (seconds[i+1]-t)*((tick-ticks[i])/(ticks[i+1]-ticks[i]))
        if not isfinite(t) or times and t <= times[-1]:
            raise ValueError("unresolved seconds, use a nearby time origin")
        times.append(t)
    return times


def _clock_checks(stream):
    """Signed time errors at independent reference pulses, never used for sync."""
    pulses = stream.get("check_sync",[])
    if not pulses:
        return []
    ticks,expected = zip(*pulses)
    if set(ticks).intersection(t for t,_ in stream["sync"]):
        raise ValueError("check pulses must be separate from synchronization ticks")
    measured = _seconds(dict(sync=stream["sync"],ticks=ticks))
    if not all(map(isfinite,expected)):
        raise ValueError("give finite check pulse seconds")
    return [dict(tick=t,error_s=x-y) for t,x,y in zip(ticks,measured,expected)]


def calibrate(reference_K, check_K):
    """Fit kelvin on counts with equal weights and score separate standards."""
    references = np.asarray(reference_K,float)
    checks = np.asarray(check_K,float)
    for data,minimum in ((references,2),(checks,1)):
        if (data.ndim != 2 or data.shape[1] != 2 or len(data)<minimum
                or not np.isfinite(data).all() or np.any(data[:,1] <= 0)):
            raise ValueError("give calibration and check pairs [count, positive kelvin]")
    x,y = references.T
    centered = x-x.mean()
    scale = centered @ centered
    if not scale:
        raise ValueError("give distinct calibration counts")
    gain = float(centered @ (y-y.mean()) / scale)
    offset = float(y.mean()-gain*x.mean())
    if not gain or not isfinite(gain) or not isfinite(offset):
        raise ValueError("unresolved temperature calibration")
    def score(data):
        errors = data[:,0]*gain+offset-data[:,1]
        return dict(errors_K=errors.tolist(),rmse_K=float(np.sqrt(np.mean(errors**2))))
    return dict(K_per_unit=gain, offset_K=offset, fit=score(references), check=score(checks),
                range_counts=[float(min(x)),float(max(x))])


def _xyz(value, shape):
    data = np.asarray(value, float)
    if data.shape != shape or not np.isfinite(data).all():
        raise ValueError("expected finite xyz coordinates for each reference")
    return data


def _register(sample, fixed, check, zero, direction, scale):
    marks = _xyz(sample["marks"], fixed.shape)*scale
    local, world = marks.mean(axis=0), fixed.mean(axis=0)
    covariance = (marks-local).T @ (fixed-world)
    if np.linalg.matrix_rank(covariance) < 2:
        raise ValueError("need noncollinear reference marks")
    u, singular, vt = np.linalg.svd(covariance)
    rotation = vt.T @ np.diag([1., 1., np.linalg.det(vt.T @ u.T)]) @ u.T
    translation = world-rotation @ local
    errors = marks @ rotation.T+translation-fixed
    def locate(key):
        return rotation @ (_xyz(sample[key], (3,))*scale)+translation
    observed = None if sample["target"] is None else float(direction @ (locate("target")-zero))
    return dict(observed_m=observed, rotation=rotation.tolist(), translation_m=translation.tolist(),
                singular_m2=singular.tolist(), check_error_m=(locate("check")-check).tolist(),
                fit_rms_m=float(np.sqrt(np.mean(np.sum(errors**2, axis=1)))))


def register(run, direction):
    """Convert one run independently of the regression or other specimens."""
    direction = _xyz(direction, (3,))
    if not np.isclose(np.linalg.norm(direction), 1., rtol=0., atol=1e-10):
        raise ValueError("give a signed unit direction")
    tracker = run["tracker"]
    fixed = _xyz(tracker["marks_m"], (len(tracker["marks_m"]),3))
    zero = _xyz(tracker["datum_m"], (3,))
    check = _xyz(tracker["check_m"], (3,))
    scale = tracker["m_per_unit"]
    if not isfinite(scale) or scale <= 0 or len(fixed)<3:
        raise ValueError("give positive tracker scale and at least three references")
    calibration = run["calibration"]
    if not isinstance(calibration,str) or not calibration.strip():
        raise ValueError("identify the independent calibration")
    rows = []
    for tick,t,s in zip(tracker["ticks"], _seconds(tracker), tracker["samples"], strict=True):
        result = (dict(observed_m=None) if s is None else
                  _register(s, fixed, check, zero, direction, scale))
        rows.append(dict(tick=t, time_s=t, **result))
    sensors = {}
    checks = {}
    fits = {}
    for key, raw in run["temperatures"].items():
        checks[key] = _clock_checks(raw)
        if "reference_K" in raw or "check_K" in raw:
            if {"K_per_unit","offset_K"} & raw.keys() or not {"reference_K","check_K"} <= raw.keys():
                raise ValueError("provide calibration and checks instead of coefficients")
            fit = fits[key] = calibrate(raw["reference_K"],raw["check_K"])
            lo,hi = fit["range_counts"]
            fit["outside_ticks"] = [t for t,x in zip(raw["ticks"],raw["values"])
                                    if x is not None and not lo <= x <= hi]
            gain, offset = fit["K_per_unit"],fit["offset_K"]
        else:
            gain, offset = raw["K_per_unit"], raw["offset_K"]
        if not isfinite(gain) or not gain or not isfinite(offset):
            raise ValueError("invalid thermometer calibration")
        values = [None if v is None else gain*v+offset for v in raw["values"]]
        if any(v is not None and not isfinite(v) for v in values) or len(values)!=len(raw["ticks"]):
            raise ValueError("give one finite or null reading per tick")
        sensors[key] = dict(times_s=_seconds(raw), values_K=values, datum_K=raw["datum_K"])
    return dict(specimen=run["specimen"], source=run["source"], calibration=calibration,
                temperatures=sensors, motion_m=[[r["time_s"],r["observed_m"]] for r in rows],
                registration=rows, thermometer_fits=fits,
                clock_checks=dict(tracker=_clock_checks(tracker),temperatures=checks))


def raw_motion(runs, *, direction, **study):
    converted = {name:register(run,direction) for name,run in runs.items()}
    return dict(converted=converted, direction=direction, **specimen_motion(converted, **study))
