"""One-way temperature response to moving contact on a matching P1 sheet."""
import json

import numpy as np
from scipy.linalg import block_diag

from os_physics import assembly, mesh
from os_physics.contact_partner import _partition
from os_physics.contact_heat import _positive
from os_physics._stops import _rule
from .shoe_partner_history import _regions
from os_physics.surface_contact import _interior
from .platen_feedback import _plate
from .shoe_partner_full import _samples, crossing
from .shoe_partner_work import sources


def exchange(rows, order=3, level=None):
    """Average pressure-weighted jump form in N, over the last leg."""
    if type(order) is not int or order < 1 or len(rows) < 2:
        raise ValueError("positive time quadrature order and a leg required")
    states = [r["partner"] for r in rows]
    if level is None:
        level = states[-1]["resident"]["level"]
    yz = np.asarray(rows[-1]["yz_m"])
    faces = np.asarray(rows[-1]["local_faces"])
    shoe = np.asarray([s["shoe_xyz_m"] for s in states])
    platen = np.asarray([s["platen_xyz_m"] for s in states])
    kn = states[-1]["kn_Pa_m"]
    xi, weights = np.polynomial.legendre.leggauss(order)
    H = np.zeros((2*len(yz), 2*len(yz)))
    for face, _, N, _, area, _, _ in _samples(yz, faces, shoe, platen, kn, _interior(level), True):
        pieces, data = _partition(platen[-2:], faces, N @ shoe[-2:, face], 1.)
        for r in pieces:
            if not r["active"]:
                continue
            f = r["face"]
            bary, depth = data[f]
            mid = .5*(r["start_s"]+r["end_s"])
            half = .5*(r["end_s"]-r["start_s"])
            t = mid+half*xi
            M = np.column_stack([np.ones_like(t), t, t*t]) @ bary.T
            den = M.sum(axis=1)
            pressure = kn*np.polynomial.polynomial.polyval(t, depth)/den
            if pressure.min() < 0. or den.min() <= 0.:
                raise ArithmeticError("unresolved sign on active segment")
            jump = np.zeros((order, 2*len(yz)))
            jump[:, face] = N
            jump[:, len(yz)+faces[f]] = -M/den[:, None]
            H += (jump.T*(pressure*weights*half*area)) @ jump
    return H


def clipped(rows, order=12, *, interval=(0., 1.), plate_faces=None):
    """Reverse the order of integration. Clip contact at each Gauss time."""
    if type(order) is not int or order < 1 or len(rows) < 2:
        raise ValueError("positive time quadrature order and a leg required")
    a, b = [r["partner"] for r in rows[-2:]]
    yz = np.asarray(rows[-1]["yz_m"])
    faces = np.asarray(rows[-1]["local_faces"])
    plate_faces = faces if plate_faces is None else np.asarray(plate_faces)
    n = len(yz)+len(a["platen_xyz_m"])
    H = np.zeros((n, n))
    rule, weight = map(np.array, zip(*_rule()))
    xi, weights = np.polynomial.legendre.leggauss(order)
    lo, hi = interval
    if not 0. <= lo < hi <= 1.:
        raise ValueError("positive normalized interval inside [0,1] required")
    for t, dt in zip(lo+(hi-lo)*(1+xi)/2, weights/2):
        shoe, platen = [(1-t)*np.asarray(a[k])+t*np.asarray(b[k])
                        for k in ("shoe_xyz_m", "platen_xyz_m")]
        for face in faces:
            area = .5*abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))
            for tri, history in _regions(face, plate_faces, [shoe], [platen]):
                ids, M = history[0]
                base = platen[ids[0], 0]
                p = b["kn_Pa_m"]*((shoe[face, 0]-base)-M @ (platen[ids, 0]-base))
                for part in _positive(tri @ p):
                    patch = part @ tri
                    N = rule @ patch
                    jump = np.column_stack([N, -N @ M])
                    index = np.r_[face, len(yz)+ids]
                    w = weight*dt*area*abs(np.linalg.det(patch))*np.maximum(0., N @ p)
                    H[np.ix_(index, index)] += (jump.T*w) @ jump
    return H


def layout(rows, *, grid=None):
    if grid is None:
        grid = mesh.solve(rows[0]["shape"], [.02, .01, .01], "shoe")
    x = np.asarray(grid["nodes_m"])
    cells = np.asarray(grid["tetrahedra"])
    nodes = np.asarray(rows[0]["nodes"])
    H, _, cap = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]), [0., 1.], [1e6])
    y, faces, storage, plate = _plate(1)
    # The thermal sheet and mechanical chart enumerate y,z differently.
    yz = np.asarray(rows[0]["yz_m"])
    partner = np.argmin(np.linalg.norm(yz[:, None]-y, axis=2), axis=1)
    if (len(yz) != len(y) or len(np.unique(partner)) != len(y)
            or not np.array_equal(y[partner], yz) or not np.array_equal(yz, x[nodes, 1:])
            or sorted(map(sorted, faces)) != sorted(map(sorted, partner[rows[0]["local_faces"]]))):
        raise ValueError("matching one-brick sheet required")
    C = np.r_[cap, storage[1:]]
    K = block_diag(H.toarray(), plate[1:, 1:])
    ids = np.r_[nodes, len(x)+partner]
    return x, y, C, K, ids


def thermal(rows, share=.5, slope_W_KN=.01, duration_s=.001, order=3, *, clip_order=None,
            capture=None):
    """Use one implicit conduction step per leg with mean contact conductance."""
    if not 0. <= slope_W_KN < np.inf or not 0. < duration_s < np.inf or len(rows) < 2:
        raise ValueError("nonnegative slope, positive duration and at least one leg required")
    x, y, C, K, ids = layout(rows)
    old = np.zeros(len(C))
    out = []
    for j in range(2, len(rows)+1):
        r = sources(rows[:j], share)
        mean = exchange(rows[:j], order) if clip_order is None else clipped(rows[:j], clip_order)
        G = np.zeros_like(K)
        G[np.ix_(ids, ids)] = slope_W_KN*mean
        Q = np.zeros(len(C))
        Q[ids] = np.r_[r["shoe_J"], r["platen_J"]]
        if capture is not None:
            capture.append((C, K, G, Q, duration_s))
        rise = np.linalg.solve(np.diag(C)+duration_s*(K+G), C*old+Q)
        storage = C*(rise-old)
        conduction = duration_s*(K @ rise)
        transfer = duration_s*(G @ rise)
        defect = storage+conduction+transfer-Q
        out.append(dict(platen_yz_m=y.tolist(), shoe_xyz_m=x.tolist(),
                        unresolved_cap_N=r["unresolved_cap_N"], mean_force_N=float(mean[:len(y), :len(y)].sum()),
                        work_J=r["work_J"], friction_J=Q.tolist(), storage_J=storage.tolist(),
                        conduction_out_J=conduction.tolist(), exchange_out_J=transfer.tolist(),
                        residual_J=defect.tolist(), shoe_K=rise[:len(x)].tolist(),
                        platen_K=rise[len(x):].tolist()))
        old = rise
    return out


if __name__ == "__main__":
    for mode in ("reset", "carried"):
        rows = crossing(0, reentry=mode)
        print(json.dumps(dict(reentry=mode, legs=thermal(rows),
                              clipped=thermal(rows, clip_order=12)), allow_nan=False), flush=True)
