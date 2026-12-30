"""Refine near the clamp while fitting both the moving joint and the taper."""
import json
import numpy as np

from .layer_brick import fitted
from .layer_taper_work import readings


def study(level, offset_um=0, hot=True):
    if type(level) is not int or level < 0 or not abs(offset_um) < 10000:
        raise ValueError("nonnegative refinement and internal interface required")
    joint = .01+offset_um*1e-6
    x = np.r_[np.linspace(0, joint, 4), np.linspace(joint, .02, 4)[1:]]
    y = np.linspace(0, .01, 5)
    for _ in range(level):
        x = np.insert(x, 1, x[1]/2)
        y = np.insert(y, 1, y[1]/2)
    state = fitted([x, y, y], hot, joint)
    _, u, residual, _, _, _, weak, free = state
    return dict(level=level, offset_um=offset_um, dofs=u.size,
                joint_imbalance_N=float(abs(np.sum(weak, axis=0)).max()),
                residual_N=float(abs(residual.ravel()[free]).max()), readings=readings(state))


if __name__ == "__main__":
    for level, offset in [(0, 0), (1, 0), (2, 0), (2, -100), (2, 100)]:
        print(json.dumps(study(level, offset), allow_nan=False), flush=True)
