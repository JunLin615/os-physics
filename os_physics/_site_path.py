"""One-way P1 material probe replay on the accepted layer clock."""
import math

import numpy as np

from .surface_contact import _travel_law


def _at(nodes, faces, point, u):
    ids = np.asarray(faces)
    tri = nodes[ids, :2]
    edges = tri[:, 1:] - tri[:, :1]
    uv = np.linalg.solve(edges.transpose(0, 2, 1), (point-tri[:, 0])[..., None])[..., 0]
    w = np.column_stack((1-uv.sum(axis=1), uv))
    index = np.argmax(w.min(axis=1))
    if w[index].min() < -1e-8:
        raise ValueError("material probe misses face at visit boundary, refine yaw_scans")
    return w[index] @ u[ids[index]]


def replay(stages, site, patch, upper, centers, rate):
    """Keep the spring and path coordinates in lower material axes."""
    from .layer_contact import _spin

    lower = site["lower"]
    law = stages[0]["case"]["patches"][patch]
    kt, mu = law["kt_Pa_m"], law["mu"]
    params = np.array([[law.get(k, 0.)] for k in
                       ("kn_Pa_m", "kt_Pa_m", "mu", "gap_m", "preload_Pa")], float)

    def trace(step, initial=False, after=False):
        summary = step["summary"][0]
        yaw = summary.get("yaw_rad", {})
        offsets = summary["travel_m"]
        top = centers[upper]
        bottom = centers[lower] + offsets.get(lower, [0., 0.])
        xy = top + offsets.get(upper, [0., 0.]) + (site["site_m"]-top) @ _spin(yaw.get(upper, 0.))
        axes = _spin(-yaw.get(lower, 0.))
        nodes = np.asarray(step["case"]["structure"]["nodes_m"])
        u = np.asarray(step["result"]["history"][0]["structure"]["displacement_m"])
        jump = _at(nodes, law["faces"], xy, u) - _at(nodes, law["other"], xy, u)
        jump[:2] = jump[:2] @ axes
        if initial:
            jump[:] = 0.
        elif "material_wear_depth_m" in step:
            # The new depth applies from the next interval onward.
            depth = (step["material_wear_depth_m"] if after else
                     step["case"]["contact_state"].get("wear_depth_m"))
            if depth is not None:
                jump[2] += sum(_at(nodes, law[key], xy, np.asarray(depth))
                               for key in ("faces", "other"))
        return (xy-bottom) @ axes, jump

    times = [0.] + [s["summary"][0]["time_s"] for s in stages]
    visits = []
    shear = np.zeros(3)
    for start, stop in site["intervals_s"]:
        first, last = (int(np.argmin(np.abs(np.subtract(times, t)))) for t in (start, stop))
        if first >= last:
            raise ValueError("unresolved material visit on layer clock")
        xy, jump = trace(stages[max(first-1, 0)], first == 0, after=True)
        gap = start-visits[-1]["end_s"] if visits else 0.
        prior = float(shear @ shear)/(2*kt)
        shear *= 0. if rate is None else math.exp(-rate*gap)
        retained = float(shear @ shear)/(2*kt)
        cap = mu*max(0., params[4,0]-params[0,0]*(params[3,0]+jump[2]))
        if np.linalg.norm(shear) > cap:
            shear *= cap/np.linalg.norm(shear)
        entry = float(shear @ shear)/(2*kt)
        visit = dict(start_s=start, end_s=stop, gap_s=gap, entry_shear_Pa=shear.tolist(),
                     relaxed_J_m2=prior-retained, clipped_J_m2=retained-entry,
                     slip_m=0., slip_work_J_m2=0., samples=[])
        visits.append(visit)
        for i in range(first, last):
            new_xy, new_jump = trace(stages[i])
            end = new_jump.copy()
            end[:2] += new_xy-xy
            anchor = jump + shear/kt
            anchor[2] = 0.
            law_result, slip, work = _travel_law(
                jump[None], np.ones(1), end[None], anchor[None],
                np.array([[0., 0., 1.]]), params, np.ones(1), True)
            shear = law_result[1][0].copy()
            visit["samples"].append(dict(time_s=times[i+1], shear_Pa=shear.tolist(),
                                         pressure_Pa=float(law_result[0][0]),
                                         slip_m=float(slip[0]), slip_work_J_m2=float(work[0])))
            visit["slip_m"] += float(slip[0])
            visit["slip_work_J_m2"] += float(work[0])
            xy, jump = trace(stages[i], after=True) if "material_wear_depth_m" in stages[i] else (new_xy, new_jump)
    return dict(rate_per_s=rate, visits=visits,
                slip_work_J_m2=sum(v["slip_work_J_m2"] for v in visits))
