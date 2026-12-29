"""Bench-z pointing proxy from independent near and far sensor footprints."""
import math

import numpy as np

from . import transfer


def solve(*, frame, source, points_m, displacement_m, near, far, baseline_m):
    """Decompose a calibrated fixed-beam reading. See docs/pad_planes.md."""
    if not math.isfinite(baseline_m) or baseline_m <= 0:
        raise ValueError("provide a positive nominal baseline_m")
    reference = dict(points_m=points_m, displacement_m=displacement_m)
    fit = dict(operation="pose", frame=frame, source=source)
    datum = transfer.solve(**fit, **reference)
    x, d = np.asarray(points_m, float), np.asarray(displacement_m, float)

    def sensor(indices, probe):
        if (type(probe) is not int or len(indices) < 3
                or any(type(i) is not int or not 0 <= i < len(x) for i in indices)
                or len(set(indices)) != len(indices) or probe not in indices):
            raise ValueError("use distinct in-range indices including the global probe index")
        ids = list(indices)
        pose = transfer.solve(**fit, points_m=x[ids], displacement_m=d[ids],
                              normals=[[0, 0, 1]]*len(ids), datum=reference)
        pose.pop("datum")

        def rigid_z(transform):
            row = np.asarray(transform["rotation"])[2] - [0., 0., 1.]
            return float(row @ x[probe] + transform["translation_m"][2])

        return dict(**pose, indices=ids, probe=probe, common_m=rigid_z(datum),
                    rigid_m=rigid_z(pose), total_m=float(d[probe, 2]))

    a, b = sensor(**near), sensor(**far)
    if set(a["indices"]).intersection(b["indices"]):
        raise ValueError("use disjoint sensor footprints")
    if x[b["probe"], 0] <= x[a["probe"], 0]:
        raise ValueError("place far probe downstream along +x")

    def angle(key):
        return math.atan2(a[key] - b[key], baseline_m)

    common, rigid, total = map(angle, ("common_m", "rigid_m", "total_m"))
    return dict(frame=frame, source=source, baseline_m=baseline_m, datum=datum,
                near=a, far=b, common_rad=common, local_rad=rigid-common,
                residual_rad=total-rigid, reading_rad=total)
