"""Retry a reversing P1 shoe at both bath starts, preserving all seed paths."""
from itertools import combinations
import json
import math

import numpy as np

from os_physics import solve
from .shoe_mismatch import pair
from .shoe_restart import coupon
from .shoe_window import request


FAILURES = (RuntimeError, ValueError, ArithmeticError, np.linalg.LinAlgError)


def segment(model, initial_K, steps, bath_K, seed_Pa):
    # Autonomous within each bath. Reconstruct the reversible stress state
    # from the accepted temperatures. Pressure is only an iteration guess.
    return solve(dict(model, initial_K=initial_K, snapshot_indices=[0, steps],
                      times_s=np.linspace(0., .5, steps+1).tolist(),
                      stop_feedback=dict(model["stop_feedback"], bath_K=bath_K,
                                         initial_Pa=seed_Pa)))


def join(model, cold, warm, window):
    patch = cold["stop_surface"]
    ids = patch["nodes"]
    stop = model["structure"]["stops"][0]
    u = np.asarray(cold["snapshots"][0]["structure"]["displacement_m"])
    initial = stop["stiffness_N_m3"]*(u[ids, 0]-stop["gap_m"])
    rows = [r["stop_feedback"] for r in cold["intervals"]+warm["intervals"]]
    if any(r["nodes"] != ids for r in rows):
        raise ValueError("inconsistent shoe nodes")
    data = dict(times_s=np.linspace(0., 1., len(rows)+1).tolist(), window_s=window,
                signed_pressure_Pa=[initial.tolist()]+[r["signed_pressure_Pa"] for r in rows])
    return dict(frame="coupon", a=dict(nodes_m=patch["points_m"], triangles=patch["faces"]),
                area_history=data)


def compare(left, right):
    r = solve(pair(left, right))["area_history"]
    return dict(disagreement_m2_s=r["disagreement_m2_s"],
                quadrature_estimate_m2_s=r["disagreement_quadrature_estimate_m2_s"],
                net_m2_s=r["b_m2_s"]-r["active_m2_s"])


def paths(model, steps, seeds, window, ref):
    trials, solved, pairs = [], {}, []
    for first in seeds:
        try:
            cold = segment(model, model["initial_K"], steps, 290., first)
        except FAILURES as exc:
            trials.extend(dict(seed_Pa=[first, second], stage="cold", unresolved=str(exc))
                          for second in seeds)
            continue
        for second in seeds:
            idx = len(trials)
            row = dict(seed_Pa=[first, second])
            trials.append(row)
            try:
                warm = segment(model, cold["temperature_K"], steps, 320., second)
                history = join(model, cold, warm, window)
                solved[idx] = history
                rows = [r["stop_feedback"] for r in cold["intervals"]+warm["intervals"]]
                row.update(heat_J=math.fsum(r["heat_J"] for r in rows),
                           iterations=[len(r["trace_Pa"]) for r in rows],
                           compression_N=[r["compression_N"] for r in rows])
            except FAILURES as exc:
                row.update(stage="warm", unresolved=str(exc))
                continue
            if ref is not None:
                try:
                    row["to_reference"] = compare(history, ref)
                except FAILURES as exc:
                    row["to_reference"] = dict(unresolved=str(exc))
    for i, j in combinations(solved, 2):
        a, b = solved[i], solved[j]
        p, q = [np.asarray(h["area_history"]["signed_pressure_Pa"]) for h in (a, b)]
        row = dict(trials=[i, j], max_pressure_difference_Pa=float(np.abs(p-q).max()))
        pairs.append(row)
        try:
            row.update(compare(a, b))
        except FAILURES as exc:
            row["unresolved"] = str(exc)
    return dict(steps_per_bath=steps, trials=trials, pairs=pairs)


def study(meshes=((2,2,1), (2,4,1), (2,2,2)), counts=(1,2), seeds=(0., 5e7),
          dense=8, window=(.25,.75), gap_um=5.04):
    if (type(dense) is not int or dense < 2 or dense % 2 or not counts
            or any(type(n) is not int or n < 1 for n in counts)):
        raise ValueError("use positive counts and an even reference count")
    if len(set(seeds)) < 2 or any(not 0 <= s < math.inf for s in seeds):
        raise ValueError("use at least two distinct nonnegative finite seeds")
    for shape in meshes:
        row = dict(mesh=shape, window_s=window, gap_um=gap_um, reference_steps_per_bath=dense)
        try:
            model, _ = coupon(*shape, gap_m=gap_um*1e-6)
        except FAILURES as exc:
            yield dict(row, stage="model", unresolved=str(exc))
            continue
        ref = None
        try:
            ref = request(shape, dense, window, gap_um)
            data = ref["area_history"].copy()
            for key in ("times_s", "signed_pressure_Pa"):
                data[key] = data[key][::2]
            row["half_to_reference"] = compare(dict(ref, area_history=data), ref)
        except FAILURES as exc:
            row["half_to_reference"] = dict(unresolved=str(exc))
        row["runs"] = [paths(model, n, seeds, window, ref) for n in counts]
        yield row


if __name__ == "__main__":
    for result in study():
        print(json.dumps(result, allow_nan=False), flush=True)
