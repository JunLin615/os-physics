"""Fixed 1 mm square exposure at the end of a translating footprint."""
import json

import numpy as np

from os_physics.overlap import _clip, _shape
from .platen_feedback import run


def sensor(x, faces):
    corners = np.array([.009, .0037])+.0005*np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
    weights = np.zeros(len(x))
    for ids in np.array(faces):
        tri = x[ids]
        inv = np.linalg.inv(tri[1:]-tri[0])
        for area, vertices in _clip(corners, tri):
            weights[ids] += area*1e6*_shape(tri, inv, vertices).mean(axis=0)
    return weights


def compare(n, steps, *, return_stroke=False):
    if steps % 4:
        raise ValueError("align exposure using a multiple of four steps")
    data = run(n, steps, width_m=.002, clipped=True, return_stroke=return_stroke, sensor=sensor)
    if "unresolved" in data:
        return data
    history = data["history"]
    count = steps//4
    result = dict(n=n, steps=steps, outward_K=sum(r["step_K_s"] for r in history[steps-count:steps])/.025,
                  turn_K=history[steps-1]["sensor_K"], final_N=history[-1]["force_N"],
                  defect_J=max(abs(r["defect_J"]) for r in history))
    if return_stroke:
        result.update(return_K=sum(r["step_K_s"] for r in history[steps:steps+count])/.025)
    return result


if __name__ == "__main__":
    for n in (4, 8, 12):
        for k in (8, 16):
            print(json.dumps(compare(n, k), allow_nan=False), flush=True)
    print(json.dumps(compare(8, 16, return_stroke=True), allow_nan=False))
