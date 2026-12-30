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
from .shoe_partner_common_heat import SHOE_SHARE, stripes
from .shoe_partner_depth import body
from .shoe_partner_face import chart, hat, piece_basis, split_contact


def responses(rows, depth, plane=1, contact_steps=1, *, conserved=False):
    """Map each substep source to every remaining end-of-leg observation."""
    ref, _ = chart(rows, plane)
    yz = ref[0]["yz_m"]
    C1, K1, left = body(yz, depth, True, True, plane)
    C2, K2, right = body(yz, depth, False, True, plane)
    C = block_diag(C1, C2)
    ids = np.r_[left, right+len(C1)]
    n = len(rows)-1
    dt = .002/n
    contact = split_contact(rows, dict(dt=dt, source=np.zeros(n)),
                            plane, plane, contact_steps)["contact"]
    probe = np.zeros((5, len(C)))
    for i, side in enumerate((left, right+len(C1))):
        corners = side[[0, plane, -plane-1, -1]]
        probe[2*i, corners] = .25
        probe[2*i+1, corners] = [-.5, .5, -.5, .5]
    probe[-1] = C.sum(axis=0)
    if conserved:
        # Restrict the varying field to 1^T C T = 0. Propagate the
        # constant-temperature part analytically across every switch.
        from scipy.linalg import null_space
        basis = null_space(probe[-1:])
        metric = basis.T @ C @ basis
        constant = probe.sum(axis=1)/probe[-1].sum()
        constant[-1] = 1.
        probe[-1] = 0.
    bank = [[] for _ in range(n)]
    future = np.zeros((0, len(C)))
    for j in reversed(range(len(contact))):
        K = block_diag(K1, K2)
        K[np.ix_(ids, ids)] += contact[j]
        if conserved:
            rates, modes = eigh(basis.T @ K @ basis, metric)
            U = basis @ modes
        else:
            rates, U = eigh(K, C)
        z = -(dt/contact_steps)*rates
        if (j+1) % contact_steps == 0:
            future = np.vstack((probe, future))
        modal = future @ U
        state = z, U[ids], modal
        if conserved:
            gain = np.tile(constant,len(modal)//len(probe))
            state = np.r_[0.,z], np.column_stack((np.ones(len(ids)),U[ids])), np.column_stack((gain,modal))
        bank[j//contact_steps].insert(0, state)
        future = (modal*np.exp(z)) @ U.T @ C
    return bank


def difference(rows, baseline, trial):
    """Trial minus baseline maps on shared material points and source times.

    Each input is (depth, plane, contact steps per leg). The two contact
    operators are held on their own grids, not recomputed on the overlay.
    """
    from math import lcm

    if (len(baseline) != 3 or len(trial) != 3
            or any(type(x) is not int or x < 1 for x in (*baseline,*trial))):
        raise ValueError("positive integer grid counts required")
    plane, steps = (lcm(baseline[i],trial[i]) for i in (1,2))
    # Both meshes cut every cell along the same diagonal. Interpolating
    # their continuous linear functions onto this common grid is exact.
    yz = np.array([[i,j] for j in range(plane+1) for i in range(plane+1)])*(.01/plane)

    def lift(grid):
        project = np.array([hat(x,grid[1]) for x in yz])
        project = block_diag(project,project)
        group = steps//grid[2]
        for leg in responses(rows,*grid):
            result = []
            for z, surface, modal in leg:
                common = project @ surface
                for j in range(group):
                    # The original response includes decay to its own step end.
                    tail = np.exp(z*((group-1-j)/group))
                    result.append((z/group,common,modal*tail))
            yield result

    bank = []
    for a,b in zip(lift(baseline),lift(trial),strict=True):
        leg = []
        for (z,u,m),(w,v,h) in zip(a,b,strict=True):
            leg.append((np.r_[z,w],np.hstack((u,v)),np.hstack((-m,h))))
        bank.append(leg)
    return bank, plane, steps


def substeps(bank, shape, piece, resolution, plane, share=.5):
    """A stroke can straddle switches. Enclose its mass once, over the union."""
    a, b = piece["fraction"]
    n = len(bank)
    bounds = []
    for j, state in enumerate(bank):
        lo, hi = max(0., n*a-j), min(1., n*b-j)
        if hi > lo:
            bounds.append(contribution(state, shape, dict(piece, fraction=[lo, hi]),
                                       resolution, plane, share))
    if not bounds:
        raise ArithmeticError("stroke outside its leg or below time resolution")
    data = np.array(bounds)
    return np.column_stack((data[:, :, 0].min(axis=0), data[:, :, 1].max(axis=0)))


def contribution(bank, shape, piece, resolution=4, plane=1, share=.5):
    z, surface, modal = bank
    # The actual shoe point and each possible platen partner deposit
    # simultaneously. Minimize and maximize over the
    # admissible barycentric simplex at each time endpoint.
    if plane == 1:
        pairs = share*(shape @ surface[:4])+(1-share)*surface[4:][piece["nodes"]]
    else:
        ids, weights = piece_basis(piece, plane)
        m = len(shape)
        partner = np.einsum("ij,ijk->ik", weights, surface[m:][ids])
        pairs = share*(shape @ surface[:m])+(1-share)*partner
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
    grid = (pairs[:, None, :]*decay) @ modal.T
    if plane == 1:
        centre, radius = piece["centre"], piece["radius"]
        lo, hi = np.maximum(0., centre-radius), np.minimum(1., centre+radius)
        values = grid.reshape(3, -1)
        ll = -_extreme(-values, lo, hi).reshape(len(knots), -1)
        hh = _extreme(values, lo, hi).reshape(len(knots), -1)
    else:
        ll, hh = grid.min(axis=0), grid.max(axis=0)
    low = (np.minimum(ll[1:], ll[:-1])-error).min(axis=0)
    high = (np.maximum(hh[1:], hh[:-1])+error).max(axis=0)
    u, v = piece["work_range_J_m2"]
    return np.column_stack((np.minimum(u*low, v*low), np.maximum(u*high, v*high)))


def study(rows, *, depth=8, order=6, divisions=4, panels=1, resolution=4, plane=1, contact_steps=1,
          share=.5, trial=None):
    if type(share) not in (int, float) or not 0 <= share <= 1:
        raise ValueError("shoe heat fraction must lie in [0,1]")
    if (len(rows) != 5 or any(type(x) is not int or x < 1 for x in (divisions, panels, resolution, plane, contact_steps))
            or any(any(row[k] != rows[0][k] for k in ("yz_m", "local_faces", "mu"))
                   or any(row["partner"][k] != rows[0]["partner"][k] for k in ("kn_Pa_m", "kt_Pa_m"))
                   for row in rows)):
        raise ValueError("use five frames on one chart with a fixed law and positive resolution")
    baseline = (depth, plane, contact_steps)
    if trial is None:
        bank = responses(rows, *baseline)
    else:
        bank, plane, contact_steps = difference(rows, baseline, trial)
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
        if plane > 1:
            shape = hat(N @ yz[face], plane)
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
                values[5*j:] += area*substeps(bank[j], shape, piece, resolution, plane, share)
    steps = []
    cumulative = [Q(), Q()]
    for span, r in zip(work, values.reshape(-1, 5, 2)):
        cumulative = [x+y for x,y in zip(cumulative, span)]
        steps.append(dict(work_J=_interval(span), cumulative_J=_interval(cumulative),
                          storage_J=r[4].tolist(), shoe_mean_K=r[0].tolist(), shoe_change_y_K=r[1].tolist(),
                          platen_mean_K=r[2].tolist(), platen_change_y_K=r[3].tolist()))
    out = dict(shoe_share=share, strokes=count, disk_updates=changes, removed_storage_J=storage,
               pair_flags=[row.get("pair_exceeded") for row in rows])
    if trial is None:
        return dict(out, contact_steps_per_leg=contact_steps, plane=plane, history=steps)
    return dict(out, baseline=baseline, trial=trial, overlay_plane=plane,
                overlay_steps_per_leg=contact_steps,
                trial_minus_baseline=[{k:v for k,v in row.items() if k.endswith("_K") or k=="storage_J"}
                                      for row in steps],
                common_work_J=[row["work_J"] for row in steps],
                storage_zero_included=[lo <= 0 <= hi for lo,hi in
                                       (row["storage_J"] for row in steps)])


def matched(report):
    """Match thermal and strip settings for a saved five-frame mechanical path."""
    inp = report["inputs"]
    a, b = inp["depth"]
    if (not inp.get("segment_pulses") or not inp["consistent"] or a != b
            or inp["plane"] != inp["plate_plane"] or inp["bins"] % 2
            or len(report["history"][-1]["force_N"]) != 5
            or list(inp["cuts_m"]) != [1e-5, 2e-5, 3e-5]):
        raise ValueError("need five saves, matched grids, consistent capacity and default strip cuts")
    return dict(depth=a, plane=inp["plane"], share=SHOE_SHARE, order=inp["strip_order"],
                contact_steps=inp["bins"]//2*inp.get("contact_steps", 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path")
    for name, default in (("order", 6), ("depth", 8), ("divisions", 4), ("panels", 1), ("resolution", 4)):
        parser.add_argument("--"+name, type=int, default=default)
    parser.add_argument("--plane", type=int, default=1)
    parser.add_argument("--contact-steps", type=int, default=1)
    parser.add_argument("--share", type=float, default=.5)
    parser.add_argument("--trial", type=int, nargs=3, metavar=("DEPTH","PLANE","STEPS"))
    parser.add_argument("--match-rebalance", help="JSON report of a five-save segment pulse solve")
    args = vars(parser.parse_args())
    report = args.pop("match_rebalance")
    if report:
        with open(report) as f:
            args.update(matched(json.load(f)))
    with open(args.pop("path")) as f:
        rows = json.load(f)
    print(json.dumps(study(rows if isinstance(rows, list) else rows["corrected"], **args), allow_nan=False))
