"""Reverse the integration order for synthetic space-time pressure histories."""
import json

import numpy as np

from os_physics._area_time import common_duration, duration


def rule(n):
    """Equal-area centroids of n² congruent triangles in the unit simplex."""
    if type(n) is not int or n < 1:
        raise ValueError("positive subdivision count required")
    x, y = np.tril_indices(n)
    upright = np.stack((x-y+1/3, y+1/3), axis=1)
    inverted = upright[x < n-1]+1/3
    xy = np.vstack((upright, inverted))/n
    return np.column_stack((1-xy.sum(axis=1), xy))


def active(weights, pressure):
    """Time interval of positive pressure at each fixed material point."""
    a, b = pressure @ weights.T
    rising = b > a
    root = np.divide(-a, b-a, out=np.zeros_like(a), where=b != a).clip(0, 1)
    lower = np.where(rising, root, 0.)
    upper = np.where(b == a, (a > 0).astype(float), np.where(rising, 1., root))
    return lower, upper


def compare(weights, p, q):
    x, y = active(weights, p)
    a, b = active(weights, q)
    common = np.maximum(0., np.minimum(y,b)-np.maximum(x,a))
    return np.array([(y-x).mean(), common.mean()])


def study(counts=(64,128,256), samples=20, seed=618):
    rules = [rule(n) for n in counts]
    errors = []
    times = [0.,1.]
    rng = np.random.default_rng(seed)
    for p, q in rng.normal(size=(samples,2,2,3)):
        expected = [duration(times,p,times)[0], common_duration(times,p,times,q,times)[0]]
        errors.append([abs(compare(w,p,q)-expected) for w in rules])
    differences = np.asarray(errors)
    return dict(counts=counts, samples=samples, seed=seed,
                max_abs_s=differences.max(axis=0).tolist(),
                worst_indices=differences.argmax(axis=0).tolist())


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
