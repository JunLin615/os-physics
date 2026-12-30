"""Replay the same crossing shutter witnesses after changing one Q2 mesh axis."""
import argparse
import json

import numpy as np

from .base_critical import support
from .base_factor import Elastic, _weights
from .base_matrix import taylor, real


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


def replay(nx, ny, nz, gates):
    """Taylor gate means at supplied physical intervals, without clock optimization."""
    _, _, times, drive, tau = support(1)
    pairs = np.array(list(gates.values()), float)
    if (pairs.shape != (len(gates), 2, 2) or not gates or not np.all(
            (times[0] <= pairs) & (pairs <= times[-1])) or not np.all(np.diff(pairs) > 0)):
        raise ValueError("need two increasing physical gate intervals per schedule")
    if np.finfo(real).nmant <= 52:
        raise RuntimeError("extended precision required")
    boxes = dict(first=(.08, .1, .075, .095), second=(-.01, .01, .075, .095))
    sensors, weights = _weights(nx, boxes, {"second"}, transverse=(ny, nz))
    action = Elastic(nx, transverse=(ny, nz))
    areas = taylor(action, action.base, weights, times, drive, 216.83874299135, tau,
                   pairs.ravel(), .00005, 32, integrate=True).reshape(len(gates), 2, 2, 2)
    means = (areas[:, :, 1]-areas[:, :, 0])/np.diff(pairs)
    values = means[:, 0, 0]-means[:, 1, 1]
    if not np.isfinite(values).all():
        raise ArithmeticError("unresolved Taylor replay")
    return dict(cells=[2*nx, ny, nz], sensors=sensors,
                readings_rad=dict(zip(gates, map(float, values))))


def study(report, fine):
    gates = schedules(report)
    counts = report["cells"].copy()
    counts[0] //= 2
    if any(a >= b for a, b in zip(counts, fine, strict=True)):
        raise ValueError("increase each mesh count")
    base = replay(*counts, gates)
    yield dict(axis="base", gates_s=gates, **base)
    for index, name in enumerate(("x", "y", "z", "all")):
        mesh = [b if i == index or name == "all" else a
                for i, (a, b) in enumerate(zip(counts, fine))]
        row = replay(*mesh, gates)
        changes = {k: v-base["readings_rad"][k] for k, v in row["readings_rad"].items()}
        yield dict(axis=name, change_rad=changes, **row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=argparse.FileType("r"))
    parser.add_argument("--fine", nargs=3, type=int, default=[2, 2, 2])
    args = parser.parse_args()
    for row in study(json.load(args.report), args.fine):
        print(json.dumps(row, allow_nan=False), flush=True)
