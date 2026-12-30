"""Exposure means of relative surface motion under translational base drive."""
from collections import Counter
from itertools import combinations

import numpy as np
from scipy.linalg import expm

from .frame import _array
from .sensor_log import reduce_logs
from .transfer import _project


def _means(windows, times, force, q, velocity, square, decay):
    """Integrate each modal displacement locally, restarting the area at a gate edge."""
    means = np.zeros((len(windows), len(square)))
    for j, (w2, damping) in enumerate(zip(square, decay)):
        operator = np.array([[0, 1, 0, 0, 0], [-w2, -damping, 1, 0, 0],
                             [0, 0, 0, 1, 0], [0, 0, 0, 0, 0], [1, 0, 0, 0, 0]])
        for row, (a, b) in enumerate(windows):
            for i in range(np.searchsorted(times, a, side="right")-1, np.searchsorted(times, b)):
                left, right = max(a, times[i]), min(b, times[i+1])
                slope = (force[i+1, j]-force[i, j])/(times[i+1]-times[i])
                state = np.array([q[i, j], velocity[i, j], force[i, j], slope, 0.])
                if left > times[i]:
                    state = expm(operator*(left-times[i])) @ state
                    state[-1] = 0.
                means[row, j] += expm(operator*(right-left))[-1] @ state
    return means/np.diff(windows)


def evaluate(probes, structure, times, force, q, velocity, square, decay, phi):
    """Preserve every admissible exterior projection, including empty and tied sets."""
    if not isinstance(probes, dict) or not probes:
        raise ValueError("name relative_probes")
    counts = Counter(tuple(sorted(face)) for cell in structure["tetrahedra"]
                     for face in combinations(cell, 3))
    faces = [face for face, n in counts.items() if n == 1]
    results = {}
    for name, spec in probes.items():
        if not isinstance(spec, dict) or spec.get("frame") != structure["frame"]:
            raise ValueError(f"probe {name} must use the structure frame")
        if set(spec)-{"point_m", "axis", "windows_s", "tolerance_m", "frame", "log"}:
            raise ValueError(f"unknown probe fields for {name}")
        axis = _array(spec["axis"], (3,), "axis")
        if not np.isclose(np.linalg.norm(axis), 1., rtol=0., atol=1e-12):
            raise ValueError("use a unit probe axis")
        point = _array(spec["point_m"], (3,), "point_m")
        windows = np.asarray(spec["windows_s"], float)
        if (windows.ndim != 2 or windows.shape[1] != 2 or not len(windows)
                or not np.all((times[0] <= windows) & (windows <= times[-1]))
                or not np.all(np.diff(windows) > 0)):
            raise ValueError("need positive probe windows inside base history")
        candidates = []
        _, _, coverage = _project([point], structure["nodes_m"], faces, spec["tolerance_m"],
                                  candidates=candidates)
        row = dict(frame=structure["frame"], point_m=point.tolist(), axis=axis.tolist(),
                   windows_s=windows.tolist(), coverage=coverage, candidates=candidates)
        if "log" in spec:
            row["log"] = reduce_logs(windows, {name: spec["log"]})[name]
        if candidates:
            means = _means(windows, times, force, q, velocity, square, decay)
            for candidate in candidates:
                shape = phi.reshape(-1, 3, len(square))[candidate["vertices"]]
                projection = np.einsum("i,j,ijk->k", candidate["weights"], axis, shape)
                predicted = means @ projection
                candidate["predicted_m"] = predicted.tolist()
                if "log" in row:
                    candidate["predicted_minus_log_m"] = (predicted-row["log"]["readings_m"]).tolist()
        results[name] = row
    return results
