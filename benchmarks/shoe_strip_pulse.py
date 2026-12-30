"""Resolve the last interval's heat pulse on a frozen rocking path."""
import json

import numpy as np
from scipy.sparse import diags

from os_physics import assembly, mesh, _sparse
from os_physics.contact_heat import interval
from os_physics.surface_contact import _interior
from .shoe_strip_balance import stroke
from .shoe_strip_ramp import _pieces, _point


def _samples(rows, yz, fronts, level):
    if any("partner" in row for row in rows):
        from .shoe_strip_traction import Traction

        if fronts is None or not all("partner" in row for row in rows):
            raise ValueError("updated partners require the complete fixed sampling history")
        rule = Traction(yz, np.array(rows[0]["local_faces"]), fronts, level, rows[0]["mu"], 1e12)
        records = [row["partner"] for row in rows]
        for record in records:
            if "resident" in record:
                raise ValueError("thermal replay requires the same mechanical quadrature")
            if (not np.array_equal(record.get("shoe_shape"), rule.N)
                    or not np.array_equal(record.get("area_m2"), rule.weight)):
                raise ValueError("thermal points must match moving mechanical samples")
        p = np.asarray([record["signed_Pa"] for record in records])
        trial = np.asarray([record["trial_Pa"] for record in records])
        for i, (N, weight) in enumerate(zip(rule.N, rule.weight)):
            if p[-2:, i].max() <= 0.:
                continue
            ids = np.flatnonzero(N)
            yield ids, N[ids], weight, p[:, i], trial[:, i]
        return
    p = np.array([r["signed_Pa"] for r in rows])
    cuts = p if fronts is None else np.asarray(fronts)
    if (cuts.ndim != 2 or not len(cuts) or cuts.shape[1] != len(yz)
            or not np.isfinite(cuts).all()):
        raise ValueError("partition requires finite signed pressure rows on this face mesh")
    trial = np.array([r["trial_Pa"] for r in rows])
    rule = _interior(level)
    for face in np.array(rows[0]["local_faces"]):
        area = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))/2
        for tri in _pieces(cuts[:, face]):
            weight = area*abs(np.linalg.det(tri))/len(rule)
            if not weight:
                continue
            for N in rule @ tri:
                pressure = p[:, face] @ N
                if pressure[-2:].max() <= 0.:
                    continue
                shear = np.einsum("ijk,j->ik", trial[:, face], N)
                yield face, N, weight, pressure, shear


def pulse(rows, bins, level, *, sample=None, track=None, contact=None, slip=False, fronts=None):
    """Equal-duration final bins. Reuse material points for the unsplit control."""
    if (type(bins) is not int or bins < 1 or type(level) is not int or level < 0
            or len(rows) < 2 or any(r["yz_m"] != rows[0]["yz_m"] or not r["ramp"]
                                    or r["local_faces"] != rows[0]["local_faces"]
                                    or r["mu"] != rows[0]["mu"] or r["restarted"] for r in rows)):
        raise ValueError("positive bins and nonnegative level on one ramp history required")
    yz = np.array(rows[0]["yz_m"])
    mu = rows[0]["mu"]
    deposited = np.zeros((bins, len(yz)))
    reference = np.zeros(len(yz))
    events = np.zeros((bins, 3))
    for face, N, weight, pressure, shear in _samples(rows, yz, fronts, level):
        work = _point(pressure, shear, mu, 1e12)[0][-1]
        reference[face] += N*(weight*work.sum())

        def split(v):
            return np.concatenate((v[:-2], np.linspace(v[-2], v[-1], bins+1)))

        states = [] if slip else None
        energy = weight*_point(split(pressure), split(shear), mu, 1e12,
                               states=states)[0][-bins:]
        if sample is not None:
            sample(N @ yz[face], energy.sum(axis=1))
        if track is not None or contact is not None:
            # Trial = -kt * tangent, before any plastic correction.
            # In the small-rotation chart this gives counterface coordinates.
            path = N @ yz[face]-shear[-2:]/1e12
            if track is not None:
                track(path, pressure[-2:], energy.sum(axis=1))
            if contact is not None:
                kwargs = {"correction": np.array(states[-bins-1:])/1e12} if slip else {}
                contact(face, N, weight, path, pressure[-2:], energy.sum(axis=1), **kwargs)
        events += energy
        deposited[:, face] += energy.sum(axis=1)[:, None]*N
    return deposited, events, reference


def compare(bins=4, level=0, divisions=1):
    rows = stroke([0., -.04e-6, .12e-6], divisions, 1, entry=True, ramp=True,
                  rock_rad=[-2e-5, 2e-5, -2e-5])
    heat, events, reference = pulse(rows, bins, level)
    grid = mesh.solve([divisions]*3, [.02, .01, .01], "shoe")
    x = np.array(grid["nodes_m"])
    cells = np.array(grid["tetrahedra"])
    H, _, cap = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]), [0., 1.], [1e6])
    nodes = rows[0]["nodes"]
    if not np.array_equal(x[nodes, 1:], rows[0]["yz_m"]):
        raise RuntimeError("thermal mesh mismatch")
    p = np.zeros((bins+1, len(x)))
    p[:, nodes] = np.linspace(rows[-2]["signed_Pa"], rows[-1]["signed_Pa"], bins+1)
    dt = .001/bins
    # Columns share the exact nodal totals, conductance and thermal grid.
    rise = np.zeros((len(x), 2))
    bath = np.zeros(2)
    peak = []
    defect = 0.
    uniform = heat.sum(axis=0)/bins
    for i in range(bins):
        a, b = interval(x, grid["faces"]["x+"], p[i], p[i+1], .01)
        loads = np.zeros_like(rise)
        loads[nodes, 0] = heat[i]
        loads[nodes, 1] = uniform
        solve = _sparse.factor(diags(cap)+dt*(H+b), "check storage")
        old = rise
        rhs = cap[:, None]*old+loads-dt*(a @ old)
        rise = np.column_stack([solve(col) for col in rhs.T])
        outgoing = dt*(a @ old+b @ rise).sum(axis=0)
        bath += outgoing
        defect = max(defect, abs(loads.sum(axis=0)-outgoing-cap @ (rise-old)).max())
        peak.append(rise.max(axis=0).tolist())
    return dict(bins=bins, level=level, divisions=divisions,
                pair_exceeded=any(r["pair_exceeded"] for r in rows),
                bin_open_entry_persistent_J=events.tolist(),
                step_J=float(reference.sum()),
                split_defect_J=float(abs(heat.sum(axis=0)-reference).sum()),
                peak_defect_J=float(defect), bath_J=bath.tolist(), peak_K=peak)


if __name__ == "__main__":
    for n, k in ((1, 0), (4, 0), (8, 0), (8, 1)):
        print(json.dumps(compare(n, k), allow_nan=False))
