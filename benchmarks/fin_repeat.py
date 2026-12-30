"""Post-score repeatability on exact common clocks of two used Tomanek/Stutts runs."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from .fin_holdout import training
from .fin_transfer import SECOND, predict


def components(errors):
    """Orthogonal two-way decomposition. Each channel and timestamp has equal weight."""
    if errors.ndim != 2 or not errors.size or not np.isfinite(errors).all():
        raise ValueError("expected nonempty finite time by channel errors")
    overall = errors.mean()
    common = errors.mean(axis=1, keepdims=True)-overall
    fixed = errors.mean(axis=0, keepdims=True)-overall
    remaining = errors-overall-common-fixed
    rms = lambda a: float(np.sqrt(np.mean(a*a)))
    return dict(mean_K=float(overall), rmse_K=rms(errors),
                common_time_rms_K=rms(common), channel_rms_K=rms(fixed),
                interaction_rms_K=rms(remaining),
                channel_mean_K=errors.mean(axis=0).tolist(),
                channel_rmse_K=np.sqrt((errors**2).mean(axis=0)).tolist())


def shared(first, second, predictions):
    if first.shape != second.shape or any(x.shape != first.shape for x in predictions.values()):
        raise ValueError("match both measured arrays and prediction shapes")
    delta = second-first
    midpoint = (first+second)/2
    models = {}
    for name, field in predictions.items():
        a, b = components(field-first), components(field-second)
        center = components(field-midpoint)
        models[name] = dict(first=a, second=b, midpoint=center,
                            both_rmse_K=float(np.hypot(a["rmse_K"], b["rmse_K"])/np.sqrt(2)))
    return dict(rows=len(first), second_minus_first=components(delta),
                shared_floor_K=float(.5*np.sqrt(np.mean(delta**2))), models=models)


def records(first, second):
    t, train = training(first)
    if hashlib.sha256(second.read_bytes()).hexdigest() != SECOND:
        raise ValueError("expected unmodified v1 Raw_Data/50ss2.csv")
    def read(path):
        return np.loadtxt(path, delimiter=",", skiprows=1, usecols=range(7))
    left, right = read(first), read(second)
    if right.shape != (4211, 7) or not np.array_equal(right[:len(t), 0], t):
        raise ValueError("expected identical 4009 timestamps")
    _, predictions = predict(t, train, t)
    return t, left[:, 1:], right[:len(t), 1:], predictions, len(right)-len(t)


def study(first, second):
    t, a, b, predictions, extra = records(first, second)
    return dict(end_s=t[-1], unmatched_second=extra, **shared(a, b, predictions))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
