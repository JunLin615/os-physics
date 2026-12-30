"""Separate field solve from finite patch readout on a stress-free thermal gradient."""
import argparse
from fractions import Fraction as Q
import json
import math

import numpy as np

from benchmarks.solid_readings import case
from os_physics.solid_gauges import _measure, solve


def motion(points):
    """Final displacement, in metres, evaluated on represented coordinates."""
    def point(x, y, z):
        return [float(x*z/50), float(y*z/50), float((z*z-x*x-y*y)/100)]
    return [point(*map(Q, p)) for p in points]


def reference(side):
    # Uniform square, half-width h. Residual after removing centroid
    # motion and rotation uses E[q²], E[q⁴] for each in-plane coordinate.
    x, y, z = (Q(1,100), Q(1,200), Q(1,200)) if side else (Q(1,200), Q(1,200), Q(1,100))
    h = Q(3,1000)
    v, fourth = h*h/3, h**4/5
    mean = [x*z/100, y*z/100, (z*z-x*x-y*y-(0 if side else 2*v))/200]
    square = 2*z*z*v+(fourth-v*v)/2+(v*v if side else 0)
    return dict(mean_m=list(map(float, mean)), mean_rad=[float(-y/100), float(x/100), 0.],
                mean_strain=float(z/100), final_rms_m=math.sqrt(square)/50)


def errors(gauges):
    rows = {}
    for name, g in gauges.items():
        expected = reference(name == "side")
        pose = g["pose"]
        if pose["status"] != "ok" or g["uncovered_m2"] > 0:
            rows[name] = dict(unresolved="incomplete patch or pose", uncovered_m2=g["uncovered_m2"])
            continue
        rows[name] = dict(mean_strain=g["mean_strain"]-expected["mean_strain"],
                          final_rms_m=pose["residual_rms_m"][-1]-expected["final_rms_m"],
                          **{k: (np.array(pose[k])-expected[k]).tolist()
                             for k in ("mean_m", "mean_rad")})
    return rows


def audit(n, order):
    data = case(n)
    structure = data["structure"]
    structure["order"] = order
    result = solve(**data)
    end = result["snapshots"][-1]
    nodes = np.asarray(structure["nodes_m"])
    exact = dict(frame=end["frame"], displacement_m=motion(nodes))
    if order == 2:
        edges = end["mid_edges"]
        exact.update(mid_edges=edges, mid_displacement_m=motion(nodes[edges].mean(axis=1)))
    keys = ["displacement_m"]+["mid_displacement_m"]*(order == 2)
    maximum = max(float(np.max(abs(np.asarray(end[k])-exact[k]))) for k in keys)
    zero = {k: np.zeros_like(exact[k]).tolist() for k in keys}
    injected = _measure(structure, np.array(data["times_s"]), [dict(exact, **zero), exact],
                        data["gauges"], None, None)
    return dict(n=n, order=order, peak_node_error_m=maximum,
                peak_centroid_stress_Pa=float(np.max(abs(np.asarray(end["stress_Pa"])))),
                solved=errors(result["gauges"]), interpolated=errors(injected["gauges"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--divisions", type=int, nargs="+", default=[1, 2])
    args = p.parse_args()
    for n in args.divisions:
        for order in (1, 2):
            print(json.dumps(audit(n, order), allow_nan=False))
