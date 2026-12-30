"""Bound terminal force changes on a saved direct-load mechanical path."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag

from .shoe_partner_face import study as faces, piece_range, piece_basis_details
from .shoe_partner_moments import moments
from .shoe_partner_return import forward
from .shoe_partner_sheet_bounds import sensitivity
from .shoe_partner_sheet_limit import H, SCALE


# Free axial loads on the shoe. Its only expansion is along x and nu=0.
# The same normal incidence pattern as on the platen has the opposite
# sign and a tenfold uniaxial thermal stress per kelvin.
LOAD = block_diag(-10*SCALE*H[:4], SCALE*H)


def bounds(intervals, saved, residual):
    """Infinity-norm triangle inequality with a saved force defect."""
    if not 0 <= residual < np.inf:
        raise ValueError("nonnegative finite residual required")
    lo, hi = (intervals-saved[:, None]).T
    lower = max(0., max(lo.max(), -hi.min())-residual)
    upper = max(hi.max(), -lo.min())+residual
    return [float(lower), float(upper)]


def allocation_audit(pieces, plane, gain, share):
    """Fixed-path force widths and sensitivity to the capacity excess."""
    if not 0 <= share < 1:
        raise ValueError("a positive plate share is required for the excess audit")
    m = (plane+1)**2
    counts = {}
    widths = {}
    excess = np.zeros(gain.shape[1])
    total = np.zeros((len(gain), 2))
    over = missing = 0
    for i, work, piece in pieces:
        data = piece["mean"]
        if data is None:
            missing += 1
        else:
            over += data["over_capacity"]
            excess[i] += work*data["excess_fraction"]/(1-share)
        record = dict(piece, mean=data["flow_bound"] if data else None)
        ids, weights, key = piece_basis_details(record, plane, weighted=True)
        values = (gain[:, i, -m:][:, ids]*weights).sum(axis=-1)
        interval = work*np.column_stack((values.min(axis=1), values.max(axis=1)))
        total += interval
        counts[key] = counts.get(key, 0)+1
        width = widths.setdefault(key, np.zeros(len(gain)))
        width += interval[:, 1]-interval[:, 0]
    # Nonnegative source shapes on either body each sum to one.
    scale = share*abs(gain[:, :, :-m]).max(axis=2)+(1-share)*abs(gain[:, :, -m:]).max(axis=2)
    return total, dict(counts=counts, width_N={key: w.tolist() for key, w in widths.items()},
                       over_capacity=over, missing=missing, excess_J=excess.tolist(),
                       excess_effect_N=(scale @ excess).tolist())


def study(rows, *, depth=(8, 8), plane=2, plate_plane=2, consistent=True,
          bins=4, strip_order=6, cuts_m=(1e-5, 2e-5, 3e-5), allocation=1, work_moments=False):
    if not rows or any(r["platen"]["layers"] != 1 or r["platen"]["E_Pa"] != 7e9
            or r["platen"]["nu"] != .25 or r["shape"] != [1, 1, 1]
            or np.shape(r.get("cell_means_K")) != (12,) for r in rows):
        raise ValueError("use direct-load one-brick rebalanced histories")
    saved = LOAD @ rows[-1]["cell_means_K"]
    residual = rows[-1]["residual_N"][-1]
    thermal, pieces = {}, {}
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, consistent=consistent,
                    bins=bins, strip_order=strip_order, cuts_m=cuts_m, allocation=allocation, work_moments=work_moments)
    capture = faces({"path": rows}, thermal_capture=thermal, piece_capture=pieces, **settings)
    bank = thermal["path"]
    bank.pop("history")
    T, _, _, error = forward(**bank)
    weights = LOAD @ block_diag(moments(depth[0], plane, True)[0],
                                moments(depth[1], plate_plane, False)[0])
    gain = sensitivity(weights, **{k: bank[k] for k in ("C", "K", "ids", "contact", "dt")})
    q = bank["source"]
    m = (plate_plane+1)**2
    centre = (gain*q).sum(axis=(1, 2))
    fixed = (gain[:, :, :-m]*q[:, :-m]).sum(axis=(1, 2))
    ranges = fixed[:, None]+piece_range(pieces["path"], plate_plane, gain[:, :, -m:])
    result = dict(inputs=settings, heat_residual_J=error, saved_residual_N=residual,
                forward_difference_N=float(abs(weights @ T[-1]-centre).max()),
                centre_change_N=(centre-saved).tolist(), load_change_N=(ranges-saved[:, None]).tolist(),
                centre_residual_N=bounds(np.column_stack((centre, centre)), saved, residual),
                possible_residual_N=bounds(ranges, saved, residual))
    if work_moments:
        weighted = fixed[:, None]+piece_range(pieces["path"], plate_plane, gain[:, :, -m:], weighted=True)
        result.update(weighted_change_N=(weighted-saved[:, None]).tolist(),
                      weighted_residual_N=bounds(weighted, saved, residual))
        area, result["allocation_audit"] = allocation_audit(pieces["path"], plate_plane, gain, capture["share"])
        flow = fixed[:, None]+area
        result.update(flow_change_N=(flow-saved[:, None]).tolist(),
                      flow_residual_N=bounds(flow, saved, residual))
        directional = [(i, w, dict(p, mean=(p["mean"] or {}).get("direction_bound")))
                       for i, w, p in pieces["path"]]
        angle = fixed[:, None]+piece_range(directional, plate_plane, gain[:, :, -m:], weighted=True)
        result.update(direction_change_N=(angle-saved[:, None]).tolist(),
                      direction_residual_N=bounds(angle, saved, residual))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("--allocation", type=int, default=1)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--work-moments", action="store_true")
    parser.add_argument("--lumped", dest="consistent", action="store_false")
    args = vars(parser.parse_args())
    with open(args.pop("history"), encoding="utf-8") as stream:
        rows = json.load(stream)
    print(json.dumps(study(rows, **args), allow_nan=False))
