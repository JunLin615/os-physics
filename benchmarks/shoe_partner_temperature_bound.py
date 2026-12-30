"""Temperature effects of changing the work placement on a saved motion."""
import argparse
import json

import numpy as np

from .shoe_partner_face import piece_basis, study as faces
from .shoe_partner_path_bound import force_range as norm_range
from .shoe_partner_rebalance import assign, weighted_snapshots
from .shoe_partner_return import forward
from .shoe_partner_sheet_bounds import sensitivity


def node_ranges(pieces, plane, gain):
    """Batch vertex evaluation for many thermal response rows."""
    result = np.zeros((len(gain), 2))
    for index in range(gain.shape[1]):
        block = [p for p in pieces if p[0] == index]
        for start in range(0, len(block), 128):
            rows, offsets, work = [], [], []
            for _, mass, p in block[start:start+128]:
                detail = dict(p, mean=(p["mean"] or {}).get("direction_bound"))
                ids, weights = piece_basis(detail, plane, weighted=True)
                offsets.append(len(rows))
                values = np.zeros((len(ids), gain.shape[2]))
                np.put_along_axis(values, ids, weights, axis=1)
                rows.extend(values)
                work.append(mass)
            response = np.asarray(rows) @ gain[:, index].T
            result[:, 0] += work @ np.minimum.reduceat(response, offsets, axis=0)
            result[:, 1] += work @ np.maximum.reduceat(response, offsets, axis=0)
    return result


def study(rows, *, bins=4, allocation=4, reference=4, depth=(8, 8), plane=2, plate_plane=2,
          consistent=True, strip_order=6, cuts_m=(1e-5, 2e-5, 3e-5)):
    if type(reference) is not int or reference < 1:
        raise ValueError("positive reference allocation required")
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, consistent=consistent,
                    bins=bins, strip_order=strip_order, cuts_m=cuts_m, allocation=allocation)
    thermal, pieces = {}, {}
    faces({"path": rows}, thermal_capture=thermal, piece_capture=pieces, work_moments=True, **settings)
    bank = thermal["path"]
    bank.pop("history")
    q = bank["source"]
    stride = len(q)//(len(rows)-1)
    m = (plate_plane+1)**2
    q[:, -m:] = assign(pieces["path"], plate_plane, len(q), cap_chord=True)
    T, _, _, residual = forward(**bank)
    nominal = T[::stride]
    if reference == allocation:
        baseline = nominal
    else:
        baseline = weighted_snapshots(rows, dict(settings, allocation=reference), cap_chord=True)[0]
    n = T.shape[1]
    gain = np.zeros((len(rows), n, *q.shape))
    args = {k: bank[k] for k in ("C", "K", "ids", "dt")}
    for j in range(1, len(rows)):
        end = stride*j
        gain[j, :, :end] = sensitivity(np.eye(n), contact=bank["contact"][:end], **args)
    direct = (gain*q).sum(axis=(2, 3))
    plate = gain[:, :, :, -m:]
    bounds = node_ranges(pieces["path"], plate_plane, plate.reshape(-1, len(q), m))
    change = nominal-baseline-(plate*q[:, -m:]).sum(axis=(2, 3))
    delta = change[:, :, None]+bounds.reshape(len(rows), n, 2)
    history = []
    for j, intervals in enumerate(delta):
        peak = int(abs(intervals).max(axis=1).argmax())
        distance = np.maximum(intervals[:, 0], -intervals[:, 1])
        floor = int(distance.argmax()) if distance.max() > 0. else None
        history.append(dict(saved_index=j, norm_K=norm_range(intervals), node=peak,
                            lower_node=floor, lower_interval_K=None if floor is None else intervals[floor].tolist(),
                            interval_K=intervals[peak].tolist(),
                            shoe_K=norm_range(intervals[:bank["ns"]]),
                            plate_K=norm_range(intervals[bank["ns"]:]),
                            reference_change_K=float(abs(nominal[j]-baseline[j]).max())))
    return dict(inputs=settings, reference=reference, shoe_nodes=bank["ns"],
                forward_difference_K=float(abs(direct-nominal).max()), heat_residual_J=residual,
                history=history, maximum_K=norm_range(delta.reshape(-1, 2)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("--allocation", type=int, default=4)
    parser.add_argument("--reference", type=int, default=4)
    args = vars(parser.parse_args())
    with open(args.pop("history"), encoding="utf-8") as stream:
        rows = json.load(stream)
    print(json.dumps(study(rows, **args), allow_nan=False))
