"""Capture one unconstrained-load assembly for a serial clamp audit."""
import json
from unittest.mock import patch

import numpy as np

from os_physics import solid, solve
from .layer_spatial import model_for


def snapshot():
    model, _ = model_for(2, 1, True)
    for key in ("stress_points", "stress_extrema", "peak_band_Pa"):
        del model[key]
    model.update(rational_clip=True, exact_moments=True, exact_projection=True)
    assemble = solid._assemble
    captured = []

    def observe(*args, **kwargs):
        system = assemble(*args, **kwargs)
        # Keep references: the cell moments are added to f in place later.
        captured.append(system)
        return system

    with patch.object(solid, "_assemble", observe):
        result = solve(model)["mechanics"]
    (x, k, f, indices, _, edges), = captured
    u = np.vstack((result["displacement_m"], result["mid_displacement_m"])).ravel()
    r = np.vstack((result["reaction_N"], result["mid_reaction_N"])).ravel()
    if not np.array_equal(k @ u-f, r) or not np.array_equal(edges, result["mid_edges"]):
        raise ArithmeticError("captured system does not reproduce reactions")
    points = np.vstack((x, x[np.asarray(edges)].mean(axis=1)))
    clamp = points[:, 0] == 0
    w = np.zeros_like(points)
    w[clamp, 0] = (1-points[clamp, 1]/.01)**2
    free = np.repeat(~clamp, 3)
    if not np.array_equal(np.flatnonzero(free), indices):
        raise ArithmeticError("different clamp")
    v = w.ravel().copy()
    a = k.toarray()
    v[free] = np.linalg.solve(a[np.ix_(free, free)].T, -(a.T @ v)[free])
    reading = w[clamp, 0] @ r.reshape(-1, 3)[clamp, 0]
    return dict(K_N_m=a.tolist(), force_N=f.tolist(), u_m=u.tolist(), weight=w.ravel().tolist(),
                extension=v.tolist(), reading_N=float(reading), free=free.tolist())


if __name__ == "__main__":
    print(json.dumps(snapshot(), allow_nan=False))
