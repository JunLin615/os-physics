"""Cross temperature and mechanical histories on one nested terminal mesh."""
import json

import numpy as np

from os_physics import mesh
from os_physics.contact_heat import _positive
from .shoe_strip_balance import stroke


def _prolong(history, target):
    # Only the fields consumed by the restart are retained.
    source = history[-1]
    factor = target//source["divisions"]
    if not source["uniform"] or factor*source["divisions"] != target or factor < 1:
        raise ValueError("nested uniform strip meshes required")
    P = mesh.refinement(source["shape"], factor)
    grid = mesh.solve([target]*3, [.02, .01, .01], "shoe")
    nodes = grid["node_sets"]["x+"]
    trace = P[nodes][:, source["nodes"]]
    if not np.allclose(trace.sum(axis=1), 1., rtol=0., atol=1e-15):
        raise RuntimeError("incomplete trace")
    chart = np.array(grid["nodes_m"])[nodes, 1:]
    faces = np.searchsorted(nodes, grid["faces"]["x+"])
    return [dict(ramp=r["ramp"], restarted=r["restarted"], mu=r["mu"],
                 pair_limit_m=r["pair_limit_m"], pair_exceeded=r["pair_exceeded"],
                 shape=grid["shape"], uniform=True, nodes=nodes, yz_m=chart.tolist(),
                 local_faces=faces.tolist(), rise_K=(P @ r["rise_K"]).tolist(),
                 energy_J=r["energy_J"], trial_Pa=(trace @ r["trial_Pa"]).tolist(),
                 signed_Pa=(trace @ r["signed_Pa"]).tolist()) for r in history]


def _strip_weights(row, width_m):
    yz = np.array(row["yz_m"])
    y = yz[:, 0]
    weights = np.zeros_like(y)
    for face in np.array(row["local_faces"]):
        measure = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
        for tri in _positive(width_m-y[face]):
            weights[face] += measure*abs(np.linalg.det(tri))*tri.mean(axis=0)
    return weights/weights.sum()


def _strip(row, width_m):
    values = np.asarray(row["rise_K"])[row["nodes"]]
    return float(_strip_weights(row, width_m) @ values)


def compare(source=1, target=2, level=0, width_m=.001, fixed=False):
    if not 0 < width_m <= .01:
        raise ValueError("positive covered width required")
    options = dict(entry=True, ramp=True, level=level, exchange_order=4, tolerance_K=1e-16,
                   fixed=fixed, relaxation=1. if fixed else .5)
    histories = [_prolong(stroke([.16e-6, .12e-6], n, rock_rad=[-2e-5, 2e-5],
                                 durations_s=[.001]*2, **options), target)
                 for n in (source, target)]

    def solve(thermal, mechanical):
        # This deliberately inconsistent pairing is a sensitivity control.
        prior = [dict(m, rise_K=t["rise_K"], energy_J=t["energy_J"])
                 for t, m in zip(thermal, mechanical)]
        row, = stroke([.28e-6], target, rock_rad=[-2e-5], restart=prior,
                      durations_s=[.001], **options)
        return dict(strip_K=_strip(row, width_m), peak_K=max(row["rise_K"]),
                    return_J=row["input_J"], bath_J=row["bath_J"],
                    shear_z_N=row["force_N"][2], remap_defect_J=row["remap_defect_J"],
                    heat_defect_J=row["heat_defect_J"], pair_exceeded=row["pair_exceeded"]
                    or any(r["pair_exceeded"] for r in thermal))

    cases = [[solve(t, m) for m in histories] for t in histories]
    changes = {}
    for key in ("strip_K", "peak_K", "return_J", "bath_J", "shear_z_N"):
        a, b, c, d = [r[key] for row in cases for r in row]
        changes[key] = dict(thermal=c-a, mechanical=b-a, interaction=(d-c)-(b-a), total=d-a)
    return dict(source=source, target=target, level=level, width_m=width_m, fixed=fixed,
                by_thermal_mechanical=cases, changes=changes)


if __name__ == "__main__":
    print(json.dumps(compare(), allow_nan=False))
