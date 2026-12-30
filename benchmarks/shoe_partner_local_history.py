"""Replay all paired shear strokes against signed local temperature observations."""
import argparse
from fractions import Fraction as Q
import json

import numpy as np
from scipy.linalg import block_diag, eigh

from os_physics._stroke_heat import _segments
from os_physics.contact_trace import trace
from os_physics.pair_heat import _extreme
from os_physics.slip_work import _interval
from .shoe_partner_common_heat import stripes
from .shoe_partner_depth import body
from .shoe_partner_temperature import clipped


def responses(rows, depth):
    """Endpoint corner mean and right-minus-left response on each body."""
    yz = np.asarray(rows[0]["yz_m"])
    C1, K1, left = body(yz, depth, True, True)
    C2, K2, right = body(yz, depth, False, True)
    C = block_diag(C1, C2)
    ids = np.r_[left, right+len(C1)]
    # One averaged conductance per leg. All legs together last 2 ms.
    dt = .002/(len(rows)-1)
    probe = np.zeros((5, len(C)))
    for i, side in enumerate((ids[:4], ids[4:])):
        probe[2*i, side] = .25
        probe[2*i+1, side] = [-.5, .5, -.5, .5]
    probe[-1] = C.sum(axis=0)
    bank = []
    future = np.zeros((0, len(C)))
    for j in reversed(range(1, len(rows))):
        K = block_diag(K1, K2)
        K[np.ix_(ids, ids)] += .01*clipped(rows[:j+1], 4)
        rates, U = eigh(K, C)
        z = -dt*rates
        modal = np.vstack((probe, future)) @ U
        bank.append((z, U[ids], modal))
        future = (modal*np.exp(z)) @ U.T @ C
    return bank[::-1]


def contribution(bank, shape, piece, resolution=4):
    z, surface, modal = bank
    # The actual shoe point and each possible platen partner deposit
    # simultaneously. Share equally. Minimize and maximize over the
    # admissible barycentric simplex at each time endpoint.
    pairs = .5*(shape @ surface[:4]+surface[4:][piece["nodes"]])
    a, b = piece["fraction"]
    # Use shorter panels for recent heat where fast modes have not
    # decayed. The panel placement changes no stroke mass.
    rate = max(1., max(abs(z)))
    age = 1-b+1/rate
    count = max(1, int(np.ceil(resolution*np.log1p((b-a)/age))))
    knots = 1+1/rate-np.geomspace(1-a+1/rate, age, count+1)
    knots[0], knots[-1] = a, b
    decay = np.exp((1-knots[:, None])*z)
    curvature = (np.maximum(decay[1:], decay[:-1])*(z*z*abs(pairs).max(axis=0))) @ abs(modal.T)
    error = np.diff(knots)[:, None]**2/8*curvature
    centre, radius = piece["centre"], piece["radius"]
    lo, hi = np.maximum(0., centre-radius), np.minimum(1., centre+radius)
    grid = (pairs[:, None, :]*decay) @ modal.T
    values = grid.reshape(3, -1)
    ll = -_extreme(-values, lo, hi).reshape(len(knots), -1)
    hh = _extreme(values, lo, hi).reshape(len(knots), -1)
    low = (np.minimum(ll[1:], ll[:-1])-error).min(axis=0)
    high = (np.maximum(hh[1:], hh[:-1])+error).max(axis=0)
    u, v = piece["work_range_J_m2"]
    return np.column_stack((np.minimum(u*low, v*low), np.maximum(u*high, v*high)))


def study(rows, *, depth=8, order=6, divisions=4, panels=1, resolution=4):
    if (len(rows) != 5 or any(type(x) is not int or x < 1 for x in (divisions, panels, resolution))
            or any(any(row[k] != rows[0][k] for k in ("yz_m", "local_faces", "mu"))
                   or any(row["partner"][k] != rows[0]["partner"][k] for k in ("kn_Pa_m", "kt_Pa_m"))
                   for row in rows)):
        raise ValueError("use five frames on one chart with a fixed law and positive resolution")
    bank = responses(rows, depth)
    values = np.zeros((len(bank)*5, 2))
    yz = np.array(rows[0]["yz_m"])
    states = [row["partner"] for row in rows]
    platen = np.array([s["platen_xyz_m"] for s in states])
    shoe = np.array([s["shoe_xyz_m"] for s in states])
    kn, kt = states[0]["kn_Pa_m"], states[0]["kt_Pa_m"]
    work = [[Q(), Q()] for _ in bank]
    count = changes = 0
    storage = 0.
    for face, N, area in stripes(rows[0], order, (1e-5, 2e-5, 3e-5)):
        shape = np.zeros(4)
        shape[face] = N
        replay = trace(yz, rows[0]["local_faces"], platen, N @ shoe[:, face], N @ yz[face],
                       kn, kt, rows[0]["mu"], reentry=states[-1]["resident"]["reentry"],
                       work=False, disk_storage=True, record_strokes=True)
        count += len(replay["strokes"])
        changes += len(replay["storage_changes"])
        storage += area*sum(r["removed_storage_J_m2"] for r in replay["storage_changes"])
        for stroke in replay["strokes"]:
            j = stroke["leg"]
            for bounds, piece in _segments(stroke, divisions, panels):
                work[j] = [w+Q(float(area))*t for w,t in zip(work[j], bounds)]
                values[5*j:] += area*contribution(bank[j], shape, piece, resolution)
    steps = []
    cumulative = [Q(), Q()]
    for span, r in zip(work, values.reshape(-1, 5, 2)):
        cumulative = [x+y for x,y in zip(cumulative, span)]
        steps.append(dict(work_J=_interval(span), cumulative_J=_interval(cumulative),
                          storage_J=r[4].tolist(), shoe_mean_K=r[0].tolist(), shoe_change_y_K=r[1].tolist(),
                          platen_mean_K=r[2].tolist(), platen_change_y_K=r[3].tolist()))
    return dict(strokes=count, disk_updates=changes, removed_storage_J=storage,
                pair_flags=[row.get("pair_exceeded") for row in rows], history=steps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    for name, default in (("order", 6), ("depth", 8), ("divisions", 4), ("panels", 1), ("resolution", 4)):
        parser.add_argument("--"+name, type=int, default=default)
    args = vars(parser.parse_args())
    with open(args.pop("path")) as f:
        rows = json.load(f)
    print(json.dumps(study(rows if isinstance(rows, list) else rows["corrected"], **args), allow_nan=False))
