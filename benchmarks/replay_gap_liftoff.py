"""Full-face contact at sub-ulp lift-off in a stored coupon system."""
import argparse
from fractions import Fraction as Q
import json
from math import inf, nextafter, ulp

import numpy as np
from scipy.sparse import eye, kron

from benchmarks.replay_gap import reference
from benchmarks.replay_gap_coupled import _rows
from benchmarks.replay_gap_energy import bounds
from benchmarks.replay_gap_patch import area_band, audit
from benchmarks.replay_gap_residual import imbalance
from os_physics import _sparse
from os_physics.contact_range import contact_matrix, contact_moments, contact_resultant


def refine(k, f, t, faces, spring, gap, depth, steps, vertices=None):
    selected = _rows(t.T)
    if not all(len(row) == 1 and row[0][1] == 1 for row in selected):
        raise ValueError("expected Cartesian free coordinates")
    free = [row[0][0] for row in selected]
    base = k[free][:, free]
    direct = _sparse.factor(base, "free coupon")
    xyz = [Q(0)]*len(f)
    for i, x in zip(free, direct(f[free]).tolist()):
        xyz[i] = Q(x)
    gaps = [Q(gap)]*(len(f)//3)
    normal = kron(eye(len(gaps)), [[.6, .8, 0.]], format="csr") @ t
    history = []
    for step in range(steps+1):
        excess, lo, hi, scale = imbalance(k, f, xyz, faces, gaps, spring, depth)
        traces = [[excess[i] for i in face] for face in faces]
        norm = max(max(abs(lo[i]), abs(hi[i])) for i in free)
        history.append(nextafter(float(norm), inf))
        if step == steps:
            break
        # The floating tangent is only a preconditioner. Accumulate the
        # correction without first rounding back to the original field.
        blocks = [contact_matrix(row, depth=depth) for row in traces]
        support = _sparse.matrix(faces, blocks, len(gaps))*float(scale)
        solve = _sparse.factor(base+normal.T @ support @ normal, "face tangent")
        delta = solve(np.array([(lo[i]+hi[i])/2 for i in free], float))
        for i, x in zip(free, delta.tolist()):
            xyz[i] -= Q(x)
    error = bounds(k, free, lo, hi, scale*len(faces))
    result = dict(residual_inf_upper_history_N=history, error=error)
    if "compression_error_N" in error:
        radius = Q(error["compression_error_N"])
        means = [contact_moments(row, 0, depth=depth)["mean_m"] for row in traces]
        a, b = [scale*sum(col) for col in zip(*means)]
        result.update(compression_N=[max(0., nextafter(float(a-radius), -inf)),
                                     nextafter(float(b+radius), inf)],
                      active_share=area_band(traces, error["displacement_l2_m"], depth))
        if vertices is not None:
            patches = [dict(vertices_m=vertices[face[:3]], approach_m=trace, gap_m=0,
                            spring_N_m=scale, node_error_m=error["displacement_l2_m"])
                       for face, trace in zip(faces, traces)]
            center = contact_resultant(patches, depth=depth)["centroid_m"]
            result["pressure_center_m"] = None if center is None else [
                [nextafter(float(low), -inf), nextafter(float(high), inf)] for low, high in center]
    return result


def study(offset, depth=7, steps=4, centroid=False):
    if type(offset) is not int or abs(offset) > 1000 or type(steps) is not int or steps < 0:
        raise ValueError("choose an integer within 1000 spacings and nonnegative steps")
    gap = 2.4e-6+offset*ulp(2.4e-6)
    result = dict(offset=offset, gap_hex=gap.hex(), axial=reference(gap, True))

    def capture(k, f, t, x, cells, edges, faces, spring):
        result["stored"] = refine(k, f, t, faces, spring, gap, depth, steps,
                                  vertices=x if centroid else None)

    # Only use the assembly of the coupon. The gap is imposed inside refine.
    audit(0, 0, geometry=capture)
    if "stored" not in result:
        result["unresolved"] = "assembly unavailable"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offsets", type=int, nargs="+", default=[23, 25])
    parser.add_argument("--depth", type=int, default=7)
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--centroid", action="store_true")
    args = parser.parse_args()
    for offset in args.offsets:
        print(json.dumps(study(offset, args.depth, args.steps, args.centroid), allow_nan=False))
