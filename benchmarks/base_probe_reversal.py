"""Predeclared y reversal at the frozen Ritz cut, with a separate P1 CLI control."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics.base_response import _check_count
from .base_probe_anisotropy import directional
from .base_probe_mesh import case
from .base_probe_ritz_integrals import analytic
from .base_probe_ritz_time import reference

TIMES = np.array([0., .003, .006, .009, .012, .040])
DRIVE = np.array([0., 1., 0., -1., 0., 0.])
WINDOWS = np.array([[.002, .009], [.009, .030]])
COUNT = 172
LIMIT = 1e-8


def patch_system(p):
    m, k, load, read = analytic(p)
    k += 480.*directional(p, 90.)
    side = read.reshape(3, -1)[[0, 2, 1]].ravel()
    return dict(stiffness=np.asarray(k, float), mass=np.asarray(m, float),
                read=np.asarray([side, read], float),
                loads=np.array([np.asarray(load[:, j], float) for j in (1, 2)]))


def patch_project(system, square, modes, count):
    if square[0] <= 0:
        raise ArithmeticError("nonpositive eigenvalue")
    if count is not None:
        _check_count(count, square)
    return square, system["read"] @ modes, np.array([row @ modes for row in system["loads"]])


def patch_modes(p, count=None):
    system = patch_system(p)
    square, modes = eigh(system["stiffness"], system["mass"])
    return patch_project(system, square, modes, count)


def ritz(p, count=None):
    square, projection, loads = patch_modes(p, count)
    force = np.outer(-DRIVE, loads[0])
    means = np.empty((len(square), 2))
    for i, value in enumerate(square):
        means[i] = reference([value], [1.], force[:, i:i+1], TIMES, .005, WINDOWS.ravel(), 35)
    return means[:count].T @ projection[:, :count].T, means.T @ projection.T


def errors(reduced, full):
    difference = reduced-full
    norms = np.linalg.norm(difference, axis=1)
    return dict(reduced_minus_full_m=difference.tolist(), norms_m=norms.tolist(),
                limit_m=LIMIT, within=bool(np.all(norms <= LIMIT)))


def study():
    reduced, low = ritz(5, COUNT)
    _, high = ritz(7)
    return dict(count=COUNT, windows_s=WINDOWS.tolist(), axes=["y", "z"],
                reduced_m=reduced.tolist(), full_p5_m=low.tolist(), full_p7_m=high.tolist(),
                tail_m=(reduced-low).tolist(), space_m=(low-high).tolist(),
                **errors(reduced, high))


def request(reduced):
    data = case([6, 3, 3], "")
    del data["acceleration_logs"]
    data.update(source="Synthetic transverse reversal, isotropic point probes",
                times_s=TIMES.tolist(), base_m_s2=np.outer(DRIVE, [0., 1., 0.]).tolist())
    if reduced:
        data["count"] = COUNT
    probe = data["relative_probes"]["side"]
    data["relative_probes"] = {name: dict(probe, axis=axis, windows_s=WINDOWS.tolist())
                               for name, axis in zip(("y", "z"), np.eye(3)[1:].tolist())}
    return data


def control():
    from os_physics.project import run

    readings, projection = [], None
    for reduced in (False, True):
        result = run(request(reduced), "base_history")
        axes, bounds = [], []
        for name in ("y", "z"):
            points = result["relative_probes"][name]["candidates"]
            if len(points) != 1:
                raise ValueError("expected a unique covered point")
            point = points[0]
            key = point["vertices"], point["weights"]
            if projection is not None and key != projection:
                raise ValueError("probe projection changed")
            projection = key
            axes.append(point["predicted_m"])
            bounds.append(point["truncation"]["bound_m"])
        readings.append(np.asarray(axes).T)
    full, reduced = readings
    limit = np.asarray(bounds).T
    return dict(count=COUNT, windows_s=WINDOWS.tolist(), axes=["y", "z"],
                reduced_m=reduced.tolist(), full_m=full.tolist(), bounds_m=limit.tolist(),
                bounds_cover=bool(np.all(abs(reduced-full) <= limit)), **errors(reduced, full))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--emit", choices=["full", "reduced"])
    options.add_argument("--control", action="store_true")
    args = parser.parse_args()
    try:
        result = (request(args.emit == "reduced") if args.emit else
                  control() if args.control else study())
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        result = dict(unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
