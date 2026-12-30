"""Impulse line of action of a heated synthetic coupon with a skewed end guide."""
import argparse
import json
from math import sqrt

import numpy as np

from benchmarks.stop_footprint import snapshot
from os_physics import solve


def peak_case(axial, width, layers, skew_nm, load_N, corner, depth):
    data = snapshot(width, layers, depth or 0, axial, corner, 4.375, load_N)
    if depth is None:
        data["stops"][0]["clip_P1"] = True
    xyz = np.array(data["nodes_m"])
    for entry in data["prescribed_m"]:
        node, axis = divmod(entry[0], 3)
        if axis != 1 or xyz[node, 0] != .02:
            raise ValueError("expected right-end transverse constraints")
        entry[1] = float(skew_nm*1.e-9*(xyz[node, 2]/.01-.5))
    data["metadata"]["guide_skew_nm"] = skew_nm
    return data


def study(axial=2, width=1, layers=1, skew_nm=0., load_N=.5, corner=(1, 1), depth=None, order=8):
    data = peak_case(axial, width, layers, skew_nm, load_N, corner, depth)
    stop, = data["stops"]
    normal = np.asarray(stop["normal"])/np.linalg.norm(stop["normal"])
    detached = dict(data)
    del detached["stops"]
    ids = np.unique(stop["faces"])
    u = np.array(solve(detached)["displacement_m"])
    maximum = float(np.max(u[ids] @ normal)-stop["gap_m"])
    # At every face vertex the detached normal motion has curvature
    # -48 nm/s². Outside this interval all pressures vanish even for
    # continuous P1 clipping. Both halves follow the same equilibrium.
    half = sqrt(max(0., maximum)/24.e-9)
    if half > 4.375:
        raise ValueError("pulse extends outside the symmetric observation window")
    out = dict(shape=[axial, width, layers], guide_skew_nm=skew_nm, corner=list(corner), load_N=load_N,
               depth=depth, order=order, half_window_s=half, detached_peak_m=maximum)
    offsets, weights = np.polynomial.legendre.leggauss(order)
    force, moment = np.zeros(3), np.zeros(3)
    residual = 0.
    if half:
        for xi, weight in zip(offsets, weights):
            rise = float(4.375+.5*half*(xi+1))
            data["delta_K"] = [rise]*len(u)
            state = solve(data)
            face, = state["stop_resultants"]
            residual = max(residual, state["residual_N"])
            force += half*weight*np.array(face["force_N"])
            moment += half*weight*np.array(face["moment_Nm"])
    center = None
    if force[0]:
        # r × F = M fixes r up to translation along F. Intersect with
        # the reference stop plane x = 20 mm.
        r = np.cross(force, moment)/(force @ force)
        center = (r+(.02-r[0])*force/force[0]).tolist()
    return dict(out, impulse_N_s=float(-normal @ force), moment_N_m_s=moment.tolist(),
                center_m=center, max_residual_N=residual)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--shape", type=int, nargs=3, default=(2, 1, 1))
    p.add_argument("--skew-nm", type=float, default=0.)
    p.add_argument("--load-N", type=float, default=.5)
    p.add_argument("--corner", nargs=2, type=int, default=(1, 1))
    p.add_argument("--depth", type=int)
    p.add_argument("--order", type=int, nargs="+", default=[8, 16])
    p.add_argument("--emit", action="store_true")
    a = p.parse_args()
    args = (*a.shape, a.skew_nm, a.load_N, a.corner, a.depth)
    if a.emit:
        print(json.dumps(peak_case(*args), allow_nan=False))
    else:
        for n in a.order:
            print(json.dumps(study(*args, order=n), allow_nan=False))
