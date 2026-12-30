"""Propagate shared friction allocation pieces into platen load contrasts."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh
from scipy.special import hyp1f1

from .shoe_partner_face import study as faces, piece_range
from .shoe_partner_moments import moments
from .shoe_partner_return import forward
from .shoe_partner_sheet_limit import H, SCALE, W


def sensitivity(weights, C, K, ids, contact, dt):
    """Map binned joules to several terminal temperature functionals."""
    future = np.asarray(weights)
    metric = np.diag(C) if C.ndim == 1 else C
    result = []
    for g in reversed(contact):
        A = K.copy()
        A[np.ix_(ids, ids)] += g
        rates, U = eigh(A, metric)
        z = -dt*rates
        modal = future @ U
        result.append((modal*hyp1f1(1., 2., z)) @ U[ids].T)
        future = ((modal*np.exp(z)) @ U.T) @ metric
    return np.stack(result[::-1], axis=1)


def study(rows, *, depth=(8, 8), plane=2, plate_plane=2, consistent=True, bins=4,
          strip_order=6, cuts_m=(1e-5, 2e-5, 3e-5), allocation=1):
    if any(r["platen"]["layers"] != 1 or r["platen"]["E_Pa"] != 7e9
           or r["platen"].get("nu", .25) != .25 for r in rows):
        raise ValueError("use the original one-layer 7 GPa platen with Poisson ratio .25")
    thermal, pieces = {}, {}
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, consistent=consistent,
                    bins=bins, strip_order=strip_order, cuts_m=cuts_m, allocation=allocation)
    faces({"path": rows}, thermal_capture=thermal, piece_capture=pieces, **settings)
    bank = thermal["path"]
    bank.pop("history")
    T, _, _, residual = forward(**bank)
    ns = bank["ns"]
    plate = moments(depth[1], plate_plane, False)[0]
    weights = np.zeros((2, T.shape[1]))
    weights[:, ns:] = SCALE*np.vstack((W @ H/abs(W).sum(), H[0]+2.5)) @ plate
    gain = sensitivity(weights, **{k: bank[k] for k in ("C", "K", "ids", "contact", "dt")})
    q = bank["source"]
    m = (plate_plane+1)**2
    centre = (gain*q).sum(axis=(1, 2))
    fixed = (gain[:, :, :-m]*q[:, :-m]).sum(axis=(1, 2))
    ranges = fixed[:, None]+piece_range(pieces["path"], plate_plane, gain[:, :, -m:])
    # The signed sheet contrast is an absolute value, while the second
    # lower estimate is one sided and only valid under the sign constraint.
    lo, hi = ranges[0]
    signed = max(0., lo, -hi)
    return dict(inputs=settings, residual_J=residual, centre_N=centre.tolist(),
                forward_difference_N=(weights @ T[-1]-centre).tolist(),
                ranges_N=ranges.tolist(), signed_floor_N=float(signed),
                nonnegative_floor_N=float(max(signed, ranges[1, 0])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--path", default="corrected")
    parser.add_argument("--allocation", type=int, default=1)
    parser.add_argument("--lumped", dest="consistent", action="store_false")
    args = vars(parser.parse_args())
    with open(args.pop("paths"), encoding="utf-8") as stream:
        rows = json.load(stream)[args.pop("path")]
    print(json.dumps(study(rows, **args), allow_nan=False))
