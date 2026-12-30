"""Replay the rocking shoe's last ramp with two finite thermal bodies."""
import json

import numpy as np
from scipy.linalg import block_diag

from os_physics import assembly, mesh
from os_physics.contact_track import exchange, trace
from .platen_feedback import _plate
from .shoe_strip_balance import stroke
from .shoe_strip_pulse import pulse


def _segment(path, correction, i, t):
    """Active chord. Elastic shear vanishes at an opening or an entry."""
    xy = path[0]+t[:, None]*(path[1]-path[0])
    if correction is not None:
        # A clipped endpoint lies between bin nodes. The corresponding
        # outside node has zero shear, as does the pressure crossing.
        xy += correction[i:i+2]
    return xy


def replay(rows, bins=4, level=0, n=4, *, slope_W_KN=.01, shoe_K=0., platen_K=0.,
           frozen=False, duration_s=.001, slip=False, fields=False, chords=1, fronts=None, share=.5, local=False):
    """Shoe friction share, uniform or nodal initial rises, insulated external boundaries."""
    if (any(type(k) is not int or k < 1 for k in (bins, n, chords))
            or not 0 <= share <= 1 or not 0 <= slope_W_KN < np.inf or not 0 < duration_s < np.inf
            or not np.isfinite(shoe_K).all() or not np.isfinite(platen_K).all()):
        raise ValueError("check storage mesh, bins, conductance, temperatures and duration")
    grid = mesh.solve(rows[0]["shape"], [.02, .01, .01], "shoe")
    x = np.asarray(grid["nodes_m"])
    cells = np.asarray(grid["tetrahedra"])
    nodes = np.asarray(rows[0]["nodes"])
    body = rows[0]["structure"]
    original = np.subtract(body["deformed_m"], body["displacement_m"])
    if not np.array_equal(x[nodes, 1:], rows[0]["yz_m"]) or not np.allclose(original, x, atol=1e-16, rtol=0):
        raise ValueError("need matching uniform shoe mesh")
    H, _, cap = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]), [0., 1.], [1e6])
    y, faces, storage, plate = _plate(n)
    C = np.r_[cap, storage[1:]]
    size = len(x)
    count = bins*chords
    if np.shape(shoe_K) not in ((), (size,)) or np.shape(platen_K) not in ((), (len(y),)):
        raise ValueError("supply a scalar or one initial temperature per node for each body")
    dt = duration_s/bins
    A = np.zeros((bins, len(C), len(C)))
    B = np.zeros_like(A)
    Q = np.zeros((bins, len(C)))
    missing = np.zeros((bins, 2))
    expected = travel = 0.

    def contact(face, N, area, path, pressure, energy, *, correction=None):
        # Map the point temperature back to the shoe triangle on both sides
        # of the symmetric exchange form. The plate shape varies along path.
        nonlocal expected, travel
        ids = np.r_[nodes[face], size:len(C)]
        R = block_diag(N, np.eye(len(y)))
        p, q = pressure
        lo = -p/(q-p) if p < 0 < q else 0.
        hi = p/(p-q) if p > 0 > q else 1.
        expected += slope_W_KN*area*duration_s*(hi-lo)*(max(p, 0.)+max(q, 0.))/2
        for j, heat in enumerate(energy):
            i = j//chords
            a, b = max(lo, j/count), min(hi, (j+1)/count)
            if b <= a:
                if heat:
                    raise ArithmeticError("heat during separation")
                continue
            t = np.array([a, b])
            xy = _segment(path, correction, j, t)
            if fronts is not None and slip:
                travel += area*np.linalg.norm(xy[1]-xy[0])
            if frozen:
                xy[:] = path[0]+(correction[0] if slip else 0.)
            h = slope_W_KN*area*np.maximum(0., p+t*(q-p))
            length = duration_s*(b-a)
            left, right, gap = exchange(y, faces, xy, h, length)
            # Exchange matrices refer to the active subinterval endpoints.
            # Interpolate their temperatures from the full bin endpoints.
            u, v = t*bins-i
            for bank, matrix in ((A, (1-u)*left+(1-v)*right), (B, u*left+v*right)):
                bank[i][np.ix_(ids, ids)] += R.T @ (matrix @ R)
            missing[i, 1] += gap
            if heat and share < 1:
                source = trace(y, faces, xy, [heat*(1-share)/length]*2, length)
                Q[i, size:] += source["nodal_J"]
                missing[i, 0] += source["uncovered_J"]

    loads, _, reference = pulse(rows, count, level, contact=contact, slip=slip, fronts=fronts)
    Q[:, nodes] = share*loads.reshape(bins, chords, len(nodes)).sum(axis=1)
    K = block_diag(H.toarray(), plate[1:, 1:])
    T = np.r_[np.full(size, shoe_K, float), np.full(len(y), platen_K, float)]
    history = []
    ledger = []
    for i in range(bins):
        old = T
        T = np.linalg.solve(np.diag(C)+dt*K+B[i], C*old+Q[i]-A[i] @ old)
        flow = A[i] @ old+B[i] @ T
        defect = C*(T-old)-Q[i]+flow
        history.append(dict(shoe_out_J=float(flow[:size].sum()),
                            exchange_defect_J=float(flow.sum()),
                            shoe_defect_J=float(defect[:size].sum()),
                            platen_defect_J=float(defect[size:].sum()),
                            min_K=float(T.min()), max_K=float(T.max()),
                            plate_peak_K=float(T[size:].max())))
        if local:
            # Pairwise differences avoid a large uniform-temperature term.
            conduction = dt*np.sum(K*(T[None, :]-T[:, None]), axis=1)
            values = dict(start_K=old, end_K=T, friction_J=Q[i], storage_J=C*(T-old),
                          conduction_out_J=conduction, exchange_out_J=flow,
                          residual_J=defect+conduction)
            row = dict(end_s=float((i+1)*dt), uncovered_J=float(missing[i, 0]),
                       uncovered_J_K=float(missing[i, 1]))
            for side, ids in (("shoe", slice(size)), ("platen", slice(size, None))):
                row[side] = {name: v[ids].tolist() for name, v in values.items()}
            ledger.append(row)
    covered = float((A[:, :size, :size]+B[:, :size, :size]).sum())
    result = dict(bins=bins, level=level, n=n, frozen=frozen, slope_W_KN=slope_W_KN,
                shoe_K=np.asarray(shoe_K).tolist(), platen_K=np.asarray(platen_K).tolist(), duration_s=duration_s,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                work_J=float(reference.sum()), uncovered_J=float(missing[:, 0].sum()),
                uncovered_J_K=float(missing[:, 1].sum()),
                target_J_K=float(expected), exchange_weight_defect_J_K=float(expected-covered-missing[:, 1].sum()),
                source_defect_J=float(reference.sum()-Q.sum()-missing[:, 0].sum()),
                shoe_out_J=sum(r["shoe_out_J"] for r in history), history=history)
    if local:
        result["local"] = dict(shoe_xyz_m=x.tolist(), platen_yz_m=y.tolist(),
                               shoe_capacity_J_K=cap.tolist(), platen_capacity_J_K=storage[1:].tolist(),
                               bins=ledger)
    if fronts is not None:
        result.update(shoe_storage_J=float(cap @ (T[:size]-shoe_K)),
                      platen_storage_J=float(storage[1:] @ (T[size:]-platen_K)))
        if slip:
            result["slip_chord_integral_m3"] = float(travel)
    if share != .5:
        result["shoe_share"] = share
    if chords != 1:
        result["chords"] = chords
    if slip:
        result["slip"] = True
    if fields:
        result.update(shoe_rise_K=T[:size].tolist(), platen_rise_K=T[size:].tolist())
    return result


def rocking():
    return stroke([0., -.04e-6, .12e-6], 1, 1, entry=True, ramp=True,
                  rock_rad=[-2e-5, 2e-5, -2e-5])


if __name__ == "__main__":
    rows = rocking()
    for bins, level, n in ((2, 0, 4), (4, 0, 4), (4, 1, 4), (4, 0, 8)):
        for frozen in (False, True):
            print(json.dumps(replay(rows, bins, level, n, frozen=frozen), allow_nan=False))
