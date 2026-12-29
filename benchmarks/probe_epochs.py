"""Two synthetic probe cycles separated by a relative-zero reset."""
import json

import numpy as np

from os_physics.probe_coverage import epoch_prediction
from .probe_shared import cell, reference


def study(n=4, runs=1024, seed=1578):
    truth = np.vstack(([300., 300.], reference(.3)[:, 1:]))
    y = truth+np.array([.08, .25, -.1, .12])[:, None]
    y = y+np.array([[0., .14], [0., -.09]])[:, None, :]
    y = y+.02*np.random.default_rng(seed).normal(size=(runs, *y.shape))
    train = y[:, :, :3].reshape(runs, 6, 2)
    z = y[:, :, -1, 1]-y[:, :, -1, 0]
    both = np.vstack((z, z+[.16, -.16]))
    for c, g in ((.4, .2), (.1, .05)):
        boxes = [cell(c*(.99+.02*np.array([i, i+1])/n), g,
                      .6*np.array([j, j+1])/n, 8) for i, j in np.ndindex(n, n)]
        for reset in (False, True):
            labels = [0, int(reset)]
            kept, projected, covered = np.zeros((3, 2*runs), bool)
            for box in boxes:
                p = epoch_prediction(np.concatenate((train, train)), np.tile(box[:-1], (2, 1)),
                                     np.repeat(labels, 3), [box[-1]]*2, labels, .02,
                                     measured_difference_K=both)
                kept |= p["retained"]
                projected |= p["retained"] & ((p["lower_K"] <= both)
                                               & (both <= p["upper_K"])).all(axis=1)
                covered |= p["covered"]
            yield dict(capacity_J_K=c, grid=n, seed=seed, runs=runs, allow_reset=reset,
                       empty=int((~kept[:runs]).sum()),
                       projected=projected.reshape(2, runs).sum(axis=1).tolist(),
                       joint=covered.reshape(2, runs).sum(axis=1).tolist())


if __name__ == "__main__":
    print(json.dumps(list(study())))
