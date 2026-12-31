"""Integrate volumetric heat logs onto a solver clock without extrapolation."""
import numpy as np
from scipy.sparse import csr_matrix


def log_clock(times, log):
    clock = np.asarray(log["times_s"], float)
    if (clock.ndim != 1 or len(clock) < 2 or not np.isfinite(clock).all()
            or np.any(np.diff(clock) <= 0) or clock[0] > times[0] or clock[-1] < times[-1]):
        raise ValueError("heat log times_s must increase strictly and cover the solve")
    law = log["law"]
    if law not in ("hold", "linear"):
        raise ValueError("use hold or linear for the heat log law")
    return clock, law, len(clock) if law == "linear" else len(clock)-1


def mean_weights(times, clock, law, count):
    # Split only at the two clocks' knots. On each segment a linear log
    # integrates to the duration times its value at the midpoint.
    cuts = np.union1d(times, clock[(clock > times[0]) & (clock < times[-1])])
    dt = np.diff(cuts)
    i, j = (np.searchsorted(a, cuts[:-1], side="right")-1 for a in (times, clock))
    weight = dt/np.diff(times)[i]
    if law == "linear":
        fraction = ((cuts[:-1]-clock[j])+dt/2)/np.diff(clock)[j]
        weight = np.r_[weight*(1-fraction), weight*fraction]
        i, j = np.r_[i, i], np.r_[j, j+1]
    return csr_matrix((weight, (i, j)), shape=(len(times)-1, count))


def generation(logs, geometry, times, n):
    if not isinstance(logs, dict) or not logs or not geometry:
        raise ValueError("generation_history requires named grid sources")
    volume = np.prod(geometry["spacing_m"])
    rates = np.zeros((len(times)-1, n))
    reports = {}
    for name, log in logs.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(log, dict)
                or set(log) != {"frame", "source", "times_s", "law", "generation_W_m3"}
                or log["frame"] != geometry["frame"] or not isinstance(log["source"], str)
                or not log["source"].strip()):
            raise ValueError("each heat log needs a name, grid frame, source, times_s, law and generation_W_m3")
        clock, law, count = log_clock(times, log)
        values = np.asarray(log["generation_W_m3"], float)
        if values.shape != (count, n) or not np.isfinite(values).all():
            raise ValueError(f"generation_W_m3 needs {count} finite rows of {n} cells")
        mean = volume*(mean_weights(times, clock, law, count) @ values)
        rates += mean
        total = mean.sum(axis=1)
        reports[name] = dict(frame=log["frame"], source=log["source"], law=law,
                             times_s=clock.tolist(), interval_mean_W=total.tolist(),
                             interval_J=(total*np.diff(times)).tolist(),
                             cell_J=(np.diff(times) @ mean).tolist())
    return rates, reports
