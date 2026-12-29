"""Reserve the last thermometer pair for a prediction with relative bias."""
import json

import numpy as np

from os_physics.probe_coverage import bias_prediction
from .probe_shared import cell, reference


def study(n=4, runs=1024, seed=1578):
    truth = np.vstack(([300., 300.], reference(.3)[:, 1:]))
    y = truth+np.array([.08, .25, -.1, .12])[:, None]+[0., .14]
    y = y+.02*np.random.default_rng(seed).normal(size=(runs, *truth.shape))
    z = y[:, -1, 1]-y[:, -1, 0]
    for c, g in ((.4, .2), (.1, .05)):
        boxes = np.array([cell(c*(.99+.02*np.array([i, i+1])/n), g,
                               .6*np.array([j, j+1])/n, 8)
                          for i, j in np.ndindex(n, n)])
        envelope = np.column_stack((boxes[:, :, 0].min(axis=0), boxes[:, :, 1].max(axis=0)))
        for name, library in (("envelope", [envelope]), ("shared", boxes)):
            retained = np.zeros(runs, bool)
            hits = np.zeros((runs, 2), bool)
            for box in library:
                p = bias_prediction(y[:, :-1], box[:-1], box[-1], .02)
                retained |= p["retained"]
                for j, value in enumerate((z, z+.38)):
                    hits[:, j] |= p["retained"] & (p["lower_K"] <= value) & (value <= p["upper_K"])
            yield dict(capacity_J_K=c, grid=n, method=name, seed=seed, runs=runs,
                       empty=int((~retained).sum()), covered=hits.sum(axis=0).tolist())


if __name__ == "__main__":
    print(json.dumps(list(study())))
