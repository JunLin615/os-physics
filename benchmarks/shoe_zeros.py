"""Separate pressure interpolation from implicit integration on a fixed P1 grid."""
import json

import numpy as np

from os_physics import solve
from .shoe_restart import coupon, reference


def point_pressure(row, vertices, weights):
    ids = [row["nodes"].index(i) for i in vertices]
    return float(weights @ np.asarray(row["signed_pressure_Pa"])[ids])


def events(times, values):
    return [dict(entering=b > 0, time_s=float(t+(u-t)*a/(a-b)))
            for t, u, a, b in zip(times, times[1:], values, values[1:])
            if (a > 0) != (b > 0)]


def audit(shape=(2,2,1), point_m=(.02,.0049,.0037), gap_um=5.04, steps=1, seed_Pa=0.):
    if type(steps) is not int or steps <= 0:
        raise ValueError("positive steps per bath required")
    gap = gap_um*1e-6
    model, _ = coupon(*shape, gap_m=gap)
    times = np.linspace(0., 1., 2*steps+1)
    settings = dict(mesh=model["structure"], gap_m=gap, condensed=True, point_m=point_m,
                    baths=[(.5,290.), (1.,320.)])
    ref = reference(**settings, sample_s=times)
    vertices, weights = ref["vertices"], np.asarray(ref["weights"])

    def pressure(row):
        return point_pressure(row, vertices, weights)

    sampled = list(map(pressure, ref["samples"]))
    interp = events(times, sampled)
    roots = ref["switch_s"]
    result = dict(shape=shape, point_m=point_m, gap_um=gap_um, steps=steps, seed_Pa=seed_Pa,
                  reference_s=roots, sampled=interp, reversal_Pa=sampled[steps])
    model["stop_feedback"].update(bath_K=np.repeat([290.,320.], steps).tolist(),
                                  initial_Pa=seed_Pa)
    try:
        run = solve(dict(model, times_s=times.tolist(), snapshot_indices=[0, 2*steps]))
    except RuntimeError as exc:
        return dict(result, unresolved=str(exc))
    u = np.asarray(run["snapshots"][0]["structure"]["displacement_m"])
    values = [float(5e12*(weights @ u[vertices, 0]-gap))]
    values.extend(pressure(r["stop_feedback"]) for r in run["intervals"])
    implicit = events(times, values)
    result.update(implicit=implicit, reversal_error_Pa=values[steps]-sampled[steps])
    # Only pair the simple opening then closing case with one root per bath.
    if not (len(roots) == 2 and 0 < roots[0] < .5 < roots[1] < 1
            and all([r["entering"] for r in seq] == [False, True]
                    and seq[0]["time_s"] < .5 < seq[1]["time_s"] for seq in (interp, implicit))
            and sampled[0] > 0 > sampled[steps] and sampled[-1] > 0):
        return dict(result, status="unpaired" if roots or interp or implicit else "none_detected")
    probes = [r["time_s"] for seq in (interp, implicit) for r in seq]
    check = reference(**settings, sample_s=probes)
    residual = list(map(pressure, check["samples"]))
    rows = []
    for i, root in enumerate(roots):
        a, b = interp[i]["time_s"], implicit[i]["time_s"]
        rows.append(dict(interpolation_s=a-root, integration_s=b-a, total_s=b-root,
                         sampled_residual_Pa=residual[i], implicit_residual_Pa=residual[i+2]))
    return dict(result, status="paired", errors=rows)


if __name__ == "__main__":
    for point in ((.02,.0049,.0037), (.02,.005,0.)):
        for steps in (1, 4, 8):
            print(json.dumps(audit(point_m=point, steps=steps)), flush=True)
