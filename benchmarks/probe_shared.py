"""Joint thermometer consistency under a shared drift law and relative zero."""
import json

import numpy as np

from benchmarks.probe_drift import reference
from os_physics.probe_bounds import probe_bounds
from os_physics.probe_coverage import shared_bias


def cell(capacity, contact, drift, slices):
    """Enclose the sinusoidal contact and linear lead used by reference."""
    stages = []
    for seconds, watts, (low, high) in [(10., 2.6, (.01, .01)), (4., 0., drift),
                                       (6., 0., drift)]:
        for j in range(slices):
            x, y = j/slices, (j+1)/slices
            ends = np.sin(np.pi*np.array([x, y]))
            if y == 1.:
                ends[1] = 0.
            peak = 1. if x <= .5 <= y else max(ends)
            stages.append(dict(duration_s=seconds/slices, power_W=watts,
                               link_W_K=[.118]*2,
                               contact_W_K=contact*np.array([1-high*peak, 1-low*min(ends)]),
                               lead_W_K=.01*np.array([1+2*low*x, 1+2*high*y])))
    boxes = probe_bounds(capacity, [2.95]*2, stages)[slices-1::slices]
    return np.vstack(([0., 0.], boxes[:, :, 2]-boxes[:, ::-1, 1]))


def study(n=4, slices=8, runs=4096, seed=1578):
    truth = np.vstack(([300., 300.], reference(.3)[:, 1:]))
    rng = np.random.default_rng(seed)
    y = truth+np.array([.08, .25, -.1, .12])[:, None]+[0., .14]
    y = y+.02*rng.normal(size=(runs, *truth.shape))
    results = []
    for c, g in ((.4, .2), (.1, .05)):
        boxes = np.array([cell(c*(.99+.02*np.array([i, i+1])/n), g,
                               .6*np.array([j, j+1])/n, slices)
                          for i, j in np.ndindex(n, n)])
        envelope = np.column_stack((boxes[:, :, 0].min(axis=0), boxes[:, :, 1].max(axis=0)))
        changed = y.copy()
        changed[:, 2:, 1] += [-.19, .19]
        both = np.concatenate((y, changed))
        loose = shared_bias(both, envelope, .02)["retained"]
        shared = np.zeros(2*runs, bool)
        for box in boxes:
            shared |= shared_bias(both, box, .02)["retained"]
        results.append(dict(capacity_J_K=c, envelope=loose.reshape(2, runs).sum(axis=1).tolist(),
                            shared=shared.reshape(2, runs).sum(axis=1).tolist()))
    return dict(n=n, slices=slices, runs=runs, seed=seed, retained=results)


if __name__ == "__main__":
    for n in (1, 2, 4):
        print(json.dumps(study(n)))
