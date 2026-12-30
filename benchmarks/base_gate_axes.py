"""Replay the same crossing shutter witnesses after changing one Q2 mesh axis."""
import argparse
import json

import numpy as np

from .base_critical import support
from .base_factor import Elastic, _weights
from .base_matrix import taylor, real
from .base_hex import assemble, footprint
from .base_sync import _propagate


def schedules(report):
    """Extract actual opening and closing times in seconds, including asymmetric tails."""
    grid = report["rate_partition"]
    rows = grid["rows"]
    result = {}
    for key, opposite in (("minimum", "maximum"), ("maximum", "minimum")):
        edge = grid[key]
        common = rows[edge["witness_index"]][key]
        i, j = edge["independent_witness_indices"]
        result["shared_"+key] = common["endpoints_s"]
        result["independent_"+key] = [rows[i]["axes"][0][key]["endpoints_s"],
                                      rows[j]["axes"][1][opposite]["endpoints_s"]]
    return result


def modal_means(nx, ny, nz, boxes, times, drive, tau, pairs):
    """Independent assembled, all-mode propagation at both physical gate ends."""
    from scipy.linalg import eigh

    readings = []
    for i, box in enumerate(boxes.values()):
        m, k, load, w, _ = assemble(nx, transverse=(ny, nz), bounds_m=box,
                                    allow_partial=i == 1)
        if i == 0:
            square, modes = eigh(k.toarray(), m.toarray())
            if square[0] <= 0:
                raise ValueError("check clamping")
            force = -drive @ load.T @ modes
        ends = pairs[:, i]
        values = _propagate(square, w @ modes, force, times, ends.ravel(),
                            216.83874299135, tau, False, integrate=True)
        readings.append(np.diff(values.reshape(ends.shape))[:, 0]/np.diff(ends)[:, 0])
    return readings[0]-readings[1]


def replay(nx, ny, nz, gates, *, modal=False):
    """Gate means at supplied physical intervals, without clock optimization."""
    _, _, times, drive, tau = support(1)
    pairs = np.array(list(gates.values()), float)
    if (pairs.shape != (len(gates), 2, 2) or not gates or not np.all(
            (times[0] <= pairs) & (pairs <= times[-1])) or not np.all(np.diff(pairs) > 0)):
        raise ValueError("need two increasing physical gate intervals per schedule")
    boxes = dict(first=(.08, .1, .075, .095), second=(-.01, .01, .075, .095))
    if modal:
        sensors = {k: footprint(box, k == "second") for k, box in boxes.items()}
        values = modal_means(nx, ny, nz, boxes, times, drive, tau, pairs)
    else:
        if np.finfo(real).nmant <= 52:
            raise RuntimeError("extended precision required")
        sensors, weights = _weights(nx, boxes, {"second"}, transverse=(ny, nz))
        action = Elastic(nx, transverse=(ny, nz))
        areas = taylor(action, action.base, weights, times, drive, 216.83874299135, tau,
                       pairs.ravel(), .00005, 32, integrate=True).reshape(len(gates), 2, 2, 2)
        means = (areas[:, :, 1]-areas[:, :, 0])/np.diff(pairs)
        values = means[:, 0, 0]-means[:, 1, 1]
    if not np.isfinite(values).all():
        raise ArithmeticError("unresolved gate replay")
    return dict(cells=[2*nx, ny, nz], sensors=sensors, method="modal" if modal else "taylor",
                readings_rad=dict(zip(gates, map(float, values))))


def study(report, fine, *, modal=False):
    gates = schedules(report)
    counts = report["cells"].copy()
    counts[0] //= 2
    if any(a >= b for a, b in zip(counts, fine, strict=True)):
        raise ValueError("increase each mesh count")
    base = replay(*counts, gates, modal=modal)
    yield dict(axis="base", gates_s=gates, **base)
    for index, name in enumerate(("x", "y", "z", "all")):
        mesh = [b if i == index or name == "all" else a
                for i, (a, b) in enumerate(zip(counts, fine))]
        row = replay(*mesh, gates, modal=modal)
        changes = {k: v-base["readings_rad"][k] for k, v in row["readings_rad"].items()}
        yield dict(axis=name, change_rad=changes, **row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=argparse.FileType("r"))
    parser.add_argument("--fine", nargs=3, type=int, default=[2, 2, 2])
    parser.add_argument("--modal", action="store_true")
    args = parser.parse_args()
    for row in study(json.load(args.report), args.fine, modal=args.modal):
        print(json.dumps(row, allow_nan=False), flush=True)
