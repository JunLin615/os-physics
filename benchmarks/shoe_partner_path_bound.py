"""Signed equilibrium checks at every saved position of the rocking pair."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag

from .shoe_partner_face import study as faces, piece_range
from .shoe_partner_feedback import _motion, _fixed_residuals
from .shoe_partner_force_bound import LOAD
from .shoe_partner_moments import moments
from .shoe_partner_return import forward
from .shoe_partner_sheet_bounds import sensitivity


def full_load():
    """Restore the lateral axes and signed partners in free DOF order."""
    matrix = np.zeros((24, 12))
    matrix[:12:3] = LOAD[:4]
    matrix[12::3] = LOAD[4:8]
    matrix[[16, 20, 23, 22]] = LOAD[8:]
    matrix[[13, 14, 17, 19]] = -LOAD[8:]
    return matrix


def force_range(intervals):
    """Enclose the infinity norm of a signed residual vector."""
    lo, hi = np.asarray(intervals).T
    return [float(max(0., lo.max(), -hi.min())), float(max(hi.max(), -lo.min()))]


def fixed(rows, phase, means):
    vectors = []
    rule = rows[-1]["partner"]["resident"]["reentry"]
    replay = _motion(phase, None, None, rows, np.finfo(float).max, rule, 1e-5,
                     cell_path_K=means, free_residuals=vectors)
    _fixed_residuals(rows, replay)
    return np.asarray(vectors)


def prefix_gains(bank, weights, saves):
    """Read each saved time using just the thermal steps up to it."""
    q = bank["source"]
    if saves < 2 or len(q)%(saves-1):
        raise ValueError("thermal bins must partition each saved leg")
    stride = len(q)//(saves-1)
    gains = np.zeros((saves, len(weights), *q.shape))
    args = {k: bank[k] for k in ("C", "K", "ids", "dt")}
    for j in range(1, saves):
        n = stride*j
        gains[j, :, :n] = sensitivity(weights, contact=bank["contact"][:n], **args)
    return gains


def phases(rows):
    phase = 1-abs(np.linspace(-1., 1., len(rows)))
    if (len(rows) not in (3, 5) or any(
            r["rock_rad"] != (2*f-1)*2e-5 or r["platen"]["layers"] != 1
            or r["platen"]["E_Pa"] != 7e9 or r["platen"].get("nu") != .25 or r["mu"] != .2
            or r["shape"] != [1, 1, 1] or np.shape(r.get("cell_means_K")) != (12,)
            for r, f in zip(rows, phase))):
        raise ValueError("expected a direct-load rocking path on two single bricks")
    return phase


def study(rows, *, bins=4, allocation=4, depth=(8, 8), plane=2, plate_plane=2,
          consistent=True, strip_order=6, cuts_m=(1e-5, 2e-5, 3e-5)):
    phase = phases(rows)
    thermal, pieces = {}, {}
    settings = dict(depth=depth, plane=plane, plate_plane=plate_plane, consistent=consistent,
                    bins=bins, strip_order=strip_order, cuts_m=cuts_m, allocation=allocation)
    faces({"path": rows}, thermal_capture=thermal, piece_capture=pieces, work_moments=True, **settings)
    bank = thermal["path"]
    bank.pop("history")
    T, _, _, error = forward(**bank)
    q = bank["source"]
    stride = len(q)//(len(rows)-1)
    project = block_diag(moments(depth[0], plane, True)[0], moments(depth[1], plate_plane, False)[0])
    means = T[::stride] @ project.T
    saved = np.array([r["cell_means_K"] for r in rows])
    old = fixed(rows, phase, saved)
    actual = fixed(rows, phase, means)
    matrix = full_load()
    gains = prefix_gains(bank, matrix @ project, len(rows))
    centre = old+saved @ matrix.T-(gains*q).sum(axis=(2, 3))
    m = (plate_plane+1)**2
    base = old+saved @ matrix.T-(gains[:, :, :, :-m]*q[:, :-m]).sum(axis=(2, 3))
    records = [(i, w, dict(p, mean=(p["mean"] or {}).get("direction_bound")))
               for i, w, p in pieces["path"]]
    plate = piece_range(records, plate_plane, gains[:, :, :, -m:].reshape(-1, len(q), m),
                        weighted=True).reshape(len(rows), 24, 2)
    intervals = base[:, :, None]-plate[:, :, ::-1]
    history = []
    for j, r in enumerate(rows):
        history.append(dict(saved_N=r["residual_N"][-1], replay_N=float(abs(old[j]).max()),
                            centre_N=float(abs(actual[j]).max()),
                            forward_difference_N=float(abs(centre[j]-actual[j]).max()),
                            components_N=intervals[j].tolist(), norm_N=force_range(intervals[j])))
    return dict(inputs=settings, history=history, heat_residual_J=error,
                maximum_N=np.max([r["norm_N"] for r in history], axis=0).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history")
    parser.add_argument("--allocation", type=int, default=4)
    parser.add_argument("--bins", type=int, default=4)
    args = vars(parser.parse_args())
    with open(args.pop("history"), encoding="utf-8") as stream:
        rows = json.load(stream)
    print(json.dumps(study(rows, **args), allow_nan=False))
