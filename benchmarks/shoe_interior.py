"""Same-mesh independent trajectory and interior contact footprint comparisons."""
import json

import numpy as np

from os_physics import solid, solve
from .shoe_restart import coupon, reference


def _clip(poly, values):
    """Intersect a barycentric polygon with a positive affine half-plane."""
    out = []
    for i, b in enumerate(poly):
        a = poly[i-1]
        left, right = a @ values, b @ values
        if (left > 0) != (right > 0):
            out.append(a+(b-a)*(left/(left-right)))
        if right > 0:
            out.append(b)
    return out


def footprint(points, faces, p, q):
    """P1 symmetric difference, integrating both missed and spurious regions."""
    x, faces, p, q = map(np.asarray, (points, faces, p, q))
    missed = extra = 0.
    for ids in faces:
        a, b, c = x[ids]
        area = np.linalg.norm(np.cross(b-a, c-a))/2

        def measure(poly):
            return area*sum(abs(np.linalg.det([poly[0], poly[i-1], poly[i]]))
                            for i in range(2, len(poly)))

        actual = _clip(np.eye(3), p[ids])
        expected = _clip(np.eye(3), q[ids])
        shared = measure(_clip(actual, q[ids]))
        missed += max(0., measure(expected)-shared)
        extra += max(0., measure(actual)-shared)
    return dict(missed_m2=float(missed), extra_m2=float(extra),
                disagreement_m2=float(missed+extra))


def compare(shape=(2, 2, 1), steps=4, gap_m=5.15e-6):
    model, node = coupon(*shape, gap_m=gap_m)
    mesh = model["structure"]
    times = np.linspace(0., 1., steps+1)
    report = dict(shape=shape, steps=steps, gap_m=gap_m)
    try:
        ref = reference(mesh, gap_m=gap_m, watch=node, sample_s=times)
        report["switch_s"] = ref["switch_s"]
        result = solve(dict(model, times_s=times.tolist(), snapshot_indices=[0, steps]))
    except RuntimeError as exc:
        return dict(report, unresolved=str(exc))

    x = mesh["nodes_m"]
    faces = mesh["stops"][0]["faces"]

    def pressure(r):
        values = np.zeros(len(x))
        values[r["nodes"]] = r["signed_pressure_Pa"]
        return values

    initial = solid.solve(**mesh, delta_K=np.subtract(model["initial_K"], 300.))
    last = mesh["stops"][0]["stiffness_N_m3"]*(initial["displacement_m"][node][0]-gap_m)
    heat = 0.
    rows, switches = [], []
    for i, interval in enumerate(result["intervals"], 1):
        r = interval["stop_feedback"]
        target = ref["samples"][i]
        p, q = pressure(r), pressure(target)
        if (last > 0) != (p[node] > 0):
            switches.append(float(times[i-1]+(times[i]-times[i-1])*last/(last-p[node])))
        last = p[node]
        heat += r["heat_J"]
        diff = abs(np.subtract(result["history_K"][i], target["temperature_K"]))
        rows.append(dict(time_s=float(times[i]), max_error_K=float(diff.max()),
                         node=int(diff.argmax()), heat_error_J=heat-target["heat_J"],
                         compression_error_N=r["compression_N"]-target["compression_N"],
                         **footprint(x, faces, p, q)))
    report.update(samples=rows, linear_switch_s=switches)
    if len(switches) == len(ref["switch_s"]) == 1:
        report["switch_error_s"] = switches[0]-ref["switch_s"][0]
    return report


if __name__ == "__main__":
    for n in (2, 4, 8, 16, 32):
        print(json.dumps(compare(steps=n)), flush=True)
