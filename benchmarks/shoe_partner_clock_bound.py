"""Separate source timing and contact timing in saved thermal loads."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag

from .shoe_partner_face import study as faces
from .shoe_partner_moments import moments
from .shoe_partner_path_bound import phases, full_load, prefix_gains, force_range
from .shoe_partner_rebalance import assign
from .shoe_partner_return import forward
from .shoe_partner_temperature_bound import node_ranges


def decompose(fine, held, coarse, group):
    """All contrasts act on the same fine-bin deposits."""
    def average(gain):
        shape = (*gain.shape[:2], -1, group, gain.shape[-1])
        return np.repeat(gain.reshape(shape).mean(axis=3), group, axis=2)

    base = np.repeat(coarse, group, axis=2)
    fixed = average(held)
    uniform = average(fine)
    return dict(total=fine-base, power=held-fixed, contact=uniform-fixed,
                interaction=fine-held-uniform+fixed, consistency=fixed-base)


def study(rows, *, bins=4, group=2, allocation=2, depth=(8, 8), plane=2, plate_plane=2,
          consistent=True, strip_order=6, cuts_m=(1e-5, 2e-5, 3e-5)):
    if type(group) is not int or group < 2:
        raise ValueError("group must be at least two")
    phases(rows)
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, consistent=consistent,
                    strip_order=strip_order, cuts_m=cuts_m)
    thermal, capture = {}, {}
    faces({"path": rows}, thermal_capture=thermal, piece_capture=capture, work_moments=True,
          bins=bins*group, allocation=allocation, **settings)
    fine = thermal["path"]
    fine.pop("history")
    pieces = capture["path"]
    other, records = {}, {}
    faces({"path": rows}, thermal_capture=other, piece_capture=records, work_moments=True,
          bins=bins, allocation=allocation*group, **settings)
    coarse = other["path"]
    coarse.pop("history")
    if any(i//group != j or w != v or a != b for (i, w, a), (j, v, b)
           in zip(pieces, records["path"], strict=True)):
        raise ArithmeticError("the two clocks do not share the same work pieces")
    held = dict(fine, contact=np.repeat(coarse["contact"], group, axis=0))
    m = (plate_plane+1)**2
    q = fine["source"]
    q[:, -m:] = assign(pieces, plate_plane, len(q), cap_chord=True)
    sums = q.reshape(-1, group, q.shape[1]).sum(axis=1)
    qc = coarse["source"]
    qc[:, -m:] = assign(records["path"], plate_plane, len(qc), cap_chord=True)
    source_gap = float(abs(sums-qc).max())
    coarse["source"] = sums

    weights = full_load() @ block_diag(moments(depth[0], plane, True)[0],
                                       moments(depth[1], plate_plane, False)[0])
    gains = decompose(*(prefix_gains(bank, weights, len(rows)) for bank in (fine, held, coarse)), group)
    data = np.stack(list(gains.values()))
    plate = data[:, :, :, :, -m:].reshape(-1, len(q), m)
    ranges = node_ranges(pieces, plate_plane, plate).reshape(*data.shape[:3], 2)
    ranges += (data[..., :-m]*q[:, :-m]).sum(axis=(-1, -2))[..., None]
    signed = (data*q).sum(axis=(-1, -2))
    result = {}
    for key, interval, centre in zip(gains, ranges, signed, strict=True):
        result[key] = dict(maximum_N=force_range(interval.reshape(-1, 2)),
                           saves_N=[force_range(row) for row in interval],
                           centre_N=centre.tolist())
    def direct(bank):
        stride = len(bank["source"])//(len(rows)-1)
        return forward(**bank)[0][::stride] @ weights.T

    return dict(inputs=dict(settings, bins=bins, group=group, allocation=allocation),
                parts=result, source_gap_J=source_gap, pieces=len(pieces),
                forward_gap_N=float(abs(direct(fine)-direct(coarse)-signed[0]).max()),
                closure_N=float(abs(signed[0]-signed[1:].sum(axis=0)).max()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("--allocation", type=int, default=2)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--group", type=int, default=2)
    args = vars(parser.parse_args())
    with open(args.pop("history"), encoding="utf-8") as stream:
        rows = json.load(stream)
    print(json.dumps(study(rows, **args), allow_nan=False))
