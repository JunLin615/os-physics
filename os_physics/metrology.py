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
    for key, raw in run["temperatures"].items():
        gain, offset = raw["K_per_unit"], raw["offset_K"]
        if not isfinite(gain) or not gain or not isfinite(offset):
            raise ValueError("invalid thermometer calibration")
        values = [None if v is None else gain*v+offset for v in raw["values"]]
        if any(v is not None and not isfinite(v) for v in values) or len(values)!=len(raw["ticks"]):
            raise ValueError("give one finite or null reading per tick")
        sensors[key] = dict(times_s=_seconds(raw), values_K=values, datum_K=raw["datum_K"])
    return dict(specimen=run["specimen"], source=run["source"], calibration=calibration,
                temperatures=sensors, motion_m=[[r["time_s"],r["observed_m"]] for r in rows],
                registration=rows)


def raw_motion(runs, *, direction, **study):
    converted = {name:register(run,direction) for name,run in runs.items()}
    return dict(converted=converted, direction=direction, **specimen_motion(converted, **study))
