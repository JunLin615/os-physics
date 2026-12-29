"""Fixed physical edge probe, distinct spatial grids and a common time window."""
import json

import numpy as np

from .shoe_restart import coupon, reference
from .shoe_zeros import events, point_pressure


def windows(times, values):
    """Positive intervals of the piecewise linear trace, clipped to the record."""
    starts = [float(times[0])] if values[0] > 0 else []
    ends = []
    for event in events(times, values):
        (starts if event["entering"] else ends).append(event["time_s"])
    if values[-1] > 0:
        ends.append(float(times[-1]))
    return list(zip(starts, ends, strict=True))


def difference(first, second):
    """Time with opposite contact indicators, in seconds."""
    common = sum(max(0., min(b, d)-max(a, c)) for a, b in first for c, d in second)
    return sum(b-a for seq in (first, second) for a, b in seq)-2*common


def evaluate(shape, y_um, subdivisions, method):
    gap = 5.04e-6
    model, _ = coupon(*shape, gap_m=gap)
    mesh = model["structure"]
    coarse = np.linspace(.25, 1., 49)
    # Refine the previously identified interval on every grid without moving the probe.
    grid = np.unique(np.r_[coarse, np.linspace(.53125, .546875, subdivisions+1)])
    run = reference(mesh, gap_m=gap, condensed=method == "DOP853", method=method,
                    baths=[(.25, 290.), (1., 305.)], sample_s=grid,
                    point_m=[.02, y_um*1e-6, 0.], rtol=1e-11)
    xyz = np.array(mesh["nodes_m"])[run["nodes"]]
    ids = np.flatnonzero(xyz[:, 2] == 0.)
    ids = ids[np.argsort(xyz[ids, 1])]
    pressures, fronts = [], []
    for row in run["samples"]:
        pressures.append(point_pressure(row, run["vertices"], np.asarray(run["weights"])))
        edge = np.asarray(row["signed_pressure_Pa"])[ids]
        if not (edge[0] < 0 < edge[-1] and np.all(np.diff(edge) > 0)):
            raise ValueError("edge does not certify a single monotone front")
        fronts.append(float(np.interp(0., edge, xyz[ids, 1])))
    sparse = windows(coarse, np.asarray(pressures)[np.searchsorted(grid, coarse)].tolist())
    dense = windows(grid, pressures)
    return dict(coarse_windows_s=sparse, windows_s=dense,
                positive_s=sum(b-a for a, b in dense),
                sampling_difference_s=difference(sparse, dense),
                sampled_front_range_m=[min(fronts), max(fronts)],
                sampled_pressure_range_Pa=[min(pressures), max(pressures)],
                evaluations=run["evaluations"])


def audit(y_um=4916.422, subdivisions=128,
          shapes=((2,2,1), (4,2,1), (2,4,1), (2,2,2), (4,4,2))):
    if type(subdivisions) is not int or subdivisions < 2 or not shapes:
        raise ValueError("need at least two subdivisions and one mesh")
    rows = []
    for shape, method in [(shapes[0], "RK45")]+[(s, "DOP853") for s in shapes]:
        row = dict(shape=shape, method=method)
        try:
            row.update(evaluate(shape, y_um, subdivisions, method))
            if rows and "windows_s" in rows[0]:
                row["difference_from_first_s"] = difference(rows[0]["windows_s"], row["windows_s"])
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            row["unresolved"] = str(exc)
        rows.append(row)
    return dict(y_um=y_um, subdivisions=subdivisions, rows=rows)


if __name__ == "__main__":
    print(json.dumps(audit(), allow_nan=False))
