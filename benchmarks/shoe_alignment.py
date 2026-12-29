"""Compare implicit contact with matched and denser ODE samples on a reversing shoe."""
import json
from itertools import combinations
from math import fsum

import numpy as np

from os_physics import solve
from .shoe_mismatch import pair
from .shoe_restart import coupon
from .shoe_window import request


def implicit(shape, times, window, gap_um, seed_Pa):
    """Assemble a P1 pressure history in the synthetic coupon coordinates."""
    steps = len(times)//2
    model, _ = coupon(*shape, gap_m=gap_um*1e-6)
    model["stop_feedback"].update(bath_K=np.repeat([290., 320.], steps).tolist(),
                                  initial_Pa=seed_Pa)
    result = solve(dict(model, times_s=times, snapshot_indices=[0, 2*steps]))
    patch = result["stop_surface"]
    stop = model["structure"]["stops"][0]
    u = np.asarray(result["snapshots"][0]["structure"]["displacement_m"])
    first = stop["stiffness_N_m3"]*(u[patch["nodes"], 0]-stop["gap_m"])
    rows = [first.tolist()]
    for step in result["intervals"]:
        feedback = step["stop_feedback"]
        if feedback["nodes"] != patch["nodes"]:
            raise ValueError("pressure order changed")
        rows.append(feedback["signed_pressure_Pa"])
    return dict(frame="coupon", a=dict(nodes_m=patch["points_m"], triangles=patch["faces"]),
                area_history=dict(times_s=times, window_s=window, signed_pressure_Pa=rows))


def alignment(histories):
    """For I, M, D, F decompose I→D via M and I→F via D on a common domain."""
    first = histories["I"]
    for item in histories.values():
        if (item["frame"] != first["frame"]
                or item["area_history"]["window_s"] != first["area_history"]["window_s"]):
            raise ValueError("match frames and windows")
    if (first["a"] != histories["M"]["a"] or first["a"] != histories["D"]["a"]
            or first["area_history"]["times_s"] != histories["M"]["area_history"]["times_s"]
            or histories["D"]["area_history"]["times_s"] != histories["F"]["area_history"]["times_s"]):
        raise ValueError("need matched meshes and sample times")
    distances, errors, net = {}, {}, {}
    for a, b in combinations("IMDF", 2):
        result = solve(pair(histories[a], histories[b]))["area_history"]
        distances[a+b] = result["disagreement_m2_s"]
        errors[a+b] = result["disagreement_quadrature_estimate_m2_s"]
        net[a+b] = result["b_m2_s"] - result["active_m2_s"]
    # For binary indicators, the triangle deficit is twice the measure
    # where the intermediate prediction differs from both endpoints.
    canceled, estimates = {}, {}
    for path in ("IMD", "IDF", "MDF", "IMF"):
        a, b, c = path
        canceled[path] = .5*fsum([distances[a+b], distances[b+c], -distances[a+c]])
        estimates[path] = .5*fsum([errors[a+b], errors[b+c], errors[a+c]])
    return dict(disagreement_m2_s=distances, net_change_m2_s=net,
                quadrature_estimate_m2_s=errors, canceled_m2_s=canceled,
                cancellation_quadrature_estimate_m2_s=estimates)


def study(steps=1, dense=8, shape=(2,2,1), fine=(4,4,2), window=(.25,.75),
          gap_um=5.04, seed_Pa=0.):
    if any(type(n) is not int or n < 1 for n in (steps, dense)) or dense % steps:
        raise ValueError("use positive steps and a dense multiple")
    report = dict(steps=steps, dense=dense, shape=shape, fine=fine, window_s=window,
                  gap_um=gap_um, seed_Pa=seed_Pa)
    stage = "reference"
    try:
        d = request(shape, dense, window, gap_um)
        f = request(fine, dense, window, gap_um)
        # Subsample a single ODE solution to isolate interpolation.
        stride = dense//steps
        m = dict(d, area_history=dict(d["area_history"]))
        for key in ("times_s", "signed_pressure_Pa"):
            m["area_history"][key] = d["area_history"][key][::stride]
        stage = "implicit"
        i = implicit(shape, m["area_history"]["times_s"], window, gap_um, seed_Pa)
        stage = "overlap"
        report.update(alignment(dict(I=i, M=m, D=d, F=f)))
    except (RuntimeError, ValueError) as exc:
        report.update(unresolved=str(exc), stage=stage)
    return report


if __name__ == "__main__":
    for n in (1, 2, 4, 8):
        print(json.dumps(study(steps=n), allow_nan=False), flush=True)
