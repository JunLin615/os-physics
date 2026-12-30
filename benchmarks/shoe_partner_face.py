"""Refine shoe thermal faces while preserving mechanical slips and deposition."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag

from os_physics import mesh
from .shoe_partner_adjoint import support
from .shoe_partner_common_heat import compare
from .shoe_partner_depth import body, spectral
from .shoe_partner_temperature import clipped, layout


def hat(yz, plane):
    """Nodal evaluation on a uniform square with lower-left to upper-right cuts."""
    p = np.clip(np.asarray(yz)/.01, 0., 1.)*plane
    ij = np.minimum(p.astype(int), plane-1)
    y, z = p-ij
    a = ij[0]+(plane+1)*ij[1]
    result = np.zeros((plane+1)**2)
    result[[a, a+1, a+plane+1, a+plane+2]] = [1-max(y,z), max(y-z,0.), max(z-y,0.), min(y,z)]
    return result


def chart(rows, plane):
    grid = mesh.solve([1, plane, plane], [.02, .01, .01], "shoe")
    nodes = np.unique(grid["faces"]["x+"])
    yz = np.asarray(grid["nodes_m"])[nodes, 1:]
    faces = np.searchsorted(nodes, grid["faces"]["x+"])
    basis = np.array([hat(p, 1) for p in yz])
    refined = []
    for r in rows:
        partner = r["partner"]
        refined.append(dict(yz_m=yz, local_faces=faces, partner=dict(
            partner, shoe_xyz_m=basis @ partner["shoe_xyz_m"])))
    return refined, block_diag(basis, np.eye(4))


def split_contact(rows, bank, plane, plate_plane, group):
    """Refine contact quadrature while preserving coarse bin energy vectors."""
    ref, _ = chart(rows, plane)
    opposite, basis = chart(rows, plate_plane)
    for r in ref:
        r["partner"]["platen_xyz_m"] = basis[:-4, :-4] @ r["partner"]["platen_xyz_m"]
    stride = len(bank["source"])*group//(len(rows)-1)
    contact = [.01*clipped(ref[:j+1], 4, interval=(k/stride, (k+1)/stride),
                           plate_faces=opposite[0]["local_faces"])
               for j in range(1, len(rows)) for k in range(stride)]
    return dict(bank, contact=np.array(contact), dt=bank["dt"]/group,
                source=np.repeat(bank["source"]/group, group, axis=0))


def remap(yz, piece, plane, nodes):
    """Enclose each refined P1 weight on one original material triangle."""
    point = np.asarray(piece["centre"]) @ yz[piece["nodes"]]
    centre = hat(point, plane)
    # On either original triangle the absolute changes in normalized
    # y, z, y-z are exactly the three barycentric changes up to order.
    distance = (nodes-point)*plane/.01
    radial = np.maximum(abs(distance).max(axis=1), abs(distance[:, 0]-distance[:, 1]))
    width = plane*max(piece["radius"])
    upper = np.clip(1-radial+width, 0., 1.)
    lower = np.clip(1-radial-width, 0., 1.)
    return centre, np.maximum(centre-lower, upper-centre)


def vertices(piece, plane):
    """Overlay the original barycentric box with the refined triangle grid."""
    centre = np.asarray(piece["centre"])
    width = np.asarray(piece["radius"])
    lo = np.maximum(0., centre-width)
    hi = np.minimum(1., centre+width)
    if piece["nodes"] == [0, 1, 3]:
        lower = np.array([1-hi[0], lo[2], lo[1]])
        upper = np.array([1-lo[0], hi[2], hi[1]])
    elif piece["nodes"] == [0, 3, 2]:
        lower = np.array([lo[1], 1-hi[0], -hi[2]])
        upper = np.array([hi[1], 1-lo[0], -lo[2]])
    else:
        raise ValueError("expected canonical mechanical triangles")
    lower *= plane
    upper *= plane
    # The only lines are constant Y, Z and Y-Z in grid units.
    y, z, d = [np.r_[a, b, np.arange(np.ceil(a), np.floor(b)+1)]
               for a, b in zip(lower, upper)]
    candidates = ([(u, v) for u in y for v in z]
                  + [(u, u-w) for u in y for w in d]
                  + [(v+w, v) for v in z for w in d])
    # Accept near-boundary candidates conservatively, without shifting
    # the bounding lines. This is not directed floating-point rounding.
    tol = 32*np.finfo(float).eps*plane
    points = np.array([(u, v, u-v) for u, v in candidates])
    ok = ((points >= lower-tol) & (points <= upper+tol)).all(axis=1)
    if not ok.any():
        raise ArithmeticError("unresolved material envelope")
    return points[ok, :2]


def _mean_points(points, piece, plane):
    # Taking the mean before evaluating test functions is legitimate
    # only on a single affine triangle of the refined chart.
    i, j = np.minimum(points.min(axis=0).astype(int), plane-1)
    d = points[:, 0]-points[:, 1]-(i-j)
    if (np.any(points.max(axis=0) > [i+1, j+1]) or d.min() < 0 < d.max()):
        return points, "crease"
    mean = piece["mean"]
    if mean is None:
        return points, "missing"
    c, r = np.array(piece["centre"]), np.array(piece["radius"])
    m, w = np.array(mean["centre"]), np.array(mean["radius"])
    lo, hi = np.maximum(c-r, m-w), np.minimum(c+r, m+w)
    if np.any(lo > hi):
        return points, "empty"
    box = dict(nodes=piece["nodes"], centre=(lo+hi)/2, radius=(hi-lo)/2)
    return np.clip(vertices(box, plane), 0., plane), "mean"


def piece_basis(piece, plane, weighted=False):
    """Refined element indices and shape values at allocation vertices."""
    return piece_basis_details(piece, plane, weighted)[:2]


def piece_basis_details(piece, plane, weighted):
    points = np.clip(vertices(piece, plane), 0., plane)
    reason = "raw"
    if weighted:
        points, reason = _mean_points(points, piece, plane)
    ij = np.minimum(points.astype(int), plane-1)
    y, z = (points-ij).T
    a = ij[:, 0]+(plane+1)*ij[:, 1]
    ids = a[:, None]+np.array([0, 1, plane+1, plane+2])
    weights = np.column_stack((1-np.maximum(y,z), np.maximum(y-z,0.),
                               np.maximum(z-y,0.), np.minimum(y,z)))
    return ids, weights, reason


def piece_range(pieces, plane, sensitivity, *, weighted=False):
    """Lower/upper plate contribution to each functional in joules."""
    total = np.zeros((len(sensitivity), 2))
    for index, work, piece in pieces:
        ids, weights = piece_basis(piece, plane, weighted)
        values = (sensitivity[:, index, ids]*weights).sum(axis=-1)
        total += work*np.column_stack((values.min(axis=1), values.max(axis=1)))
    return total


def average_bins(values, group):
    """Replace equal-width bins by their group mean, retaining the fine clock."""
    data = np.asarray(values)
    if type(group) is not int or group < 1 or len(data)%group:
        raise ValueError("group must divide the clock")
    means = data.reshape((-1, group, *data.shape[1:])).mean(axis=1)
    return np.repeat(means, group, axis=0)


def time_changes(group, fixed_contact, fine):
    """Separate power and contact timing on one common source history."""
    # Averaging sources is self-adjoint on equal bins. Use the original
    # deposits for all contrasts by averaging the sensitivities instead.
    base = average_bins(fixed_contact, group)
    uniform = average_bins(fine, group)
    return dict(time_total=fine-base, time_power=fixed_contact-base,
                time_contact=uniform-base, time_interaction=fine-fixed_contact-uniform+base)


def evaluate(rows, case, loads, bins, order, depth, plane, consistent, plate_plane, pieces, piece_bounds, mixed,
             time_group, thermal=None):
    yz = np.asarray(rows[0]["yz_m"])
    if not np.array_equal(rows[0]["local_faces"], [[0, 1, 3], [0, 3, 2]]):
        raise ValueError("expected original diagonal")
    ref, P = chart(rows, plane)
    plate_yz, plate_faces, B = yz, rows[0]["local_faces"], np.eye(4)
    if plate_plane > 1:
        plate_chart, T = chart(rows, plate_plane)
        B = T[:-4, :-4]
        plate_yz, plate_faces = plate_chart[0]["yz_m"], plate_chart[0]["local_faces"]
        P = block_diag(P[:-4, :-4], B)
        for r in ref:
            r["partner"]["platen_xyz_m"] = B @ r["partner"]["platen_xyz_m"]
    stride = 2*bins//(len(rows)-1)
    matrices = []
    refined = []
    defect = 0.
    for j in range(1, len(rows)):
        for i in range(stride):
            span = (i/stride, (i+1)/stride)
            G = .01*clipped(rows[:j+1], order, interval=span)
            H = .01*clipped(ref[:j+1], order, interval=span, plate_faces=plate_faces)
            defect = max(defect, float(abs(P.T @ H @ P-G).max()))
            matrices.append(G)
            refined.append(H)
    ids = layout(rows)[-1]
    q, r = (np.array([h[key] for h in case["history"]])[:, ids]
            for key in ("source_J", "source_radius_J"))
    source = np.zeros((2*bins, len(P)))
    m = len(B)
    spread = np.zeros((2*bins, m))
    if plate_plane == 1:
        source[:, -m:] = q[:, -4:]
        spread[:] = r[:, -4:]
    else:
        for index, work, piece in pieces:
            centre, width = remap(yz, piece, plate_plane, plate_yz)
            source[index, -m:] += work*centre
            spread[index] += work*width
    for start, point, heat in loads:
        source[start:start+len(heat), :-m] += np.outer(heat, hat(point, plane))

    def response(points, n, opposite, k, contact, step=1, save=None):
        cs, ks, left = body(points, depth[0], True, consistent, plane=n)
        cp, kp, right = body(opposite, depth[1], False, consistent, plane=k)
        C = block_diag(cs, cp) if consistent else np.r_[cs, cp]
        K, ids = block_diag(ks, kp), np.r_[left, len(cs)+right]
        if save is not None:
            save.update(C=C, K=K, ids=ids, source=source, contact=contact, ns=len(cs),
                        dt=.001/bins, history=case["history"])
        return spectral(C, K, ids, contact,
                        step*.001/bins, plate_size=len(right))

    coarse = response(yz, 1, yz, 1, matrices)
    fine = response(ref[0]["yz_m"], plane, plate_yz, plate_plane, refined, save=thermal)

    def radius(gain):
        return sum(support(v, w) for v, w in zip(gain, spread, strict=True))

    before, after = float((coarse*q).sum()), float((fine*source).sum())
    shared = radius(fine[:, -m:]-coarse[:, -4:] @ B.T)
    extra = {}
    changes = {}
    if mixed:
        # Extend either single-side sensitivity to the common fine
        # trace before forming any combinations or applying radii.
        U = block_diag(np.eye(len(P)-m), B)
        V = block_diag(P[:-m, :-4], np.eye(m))
        left = response(ref[0]["yz_m"], plane, yz, 1, [U.T @ H @ U for H in refined]) @ U.T
        right = response(yz, 1, plate_yz, plate_plane, [V.T @ H @ V for H in refined]) @ V.T
        base = coarse @ P.T
        changes = dict(shoe=left-base, plate=right-base, shoe_after_plate=fine-right,
                       plate_after_shoe=fine-left, interaction=fine-left-right+base)
    if time_group is not None:
        averaged = average_bins(refined, time_group)
        fixed = response(ref[0]["yz_m"], plane, plate_yz, plate_plane, averaged)
        changes.update(time_changes(time_group, fixed, fine))
        # Independently clip each long bin and propagate in a single
        # long step with the same total deposits and their uncertainties.
        fresh = [0.01*clipped(ref[:j+1], order, interval=(i/stride, (i+time_group)/stride),
                              plate_faces=plate_faces)
                 for j in range(1, len(rows)) for i in range(0, stride, time_group)]
        direct = response(ref[0]["yz_m"], plane, plate_yz, plate_plane, fresh, step=time_group)
        long_gain = np.repeat(direct, time_group, axis=0)
        changes["time_grouped_minus_direct"] = average_bins(fixed, time_group)-long_gain
        changes["time_direct_total"] = fine-long_gain
        extra["contact_gap_W_K"] = float(abs(averaged[::time_group]-fresh).max())
    if changes:
        extra["effects"] = {
            name: dict(value_J=float((g*source).sum()), radius_J=radius(g[:, -m:]))
            for name, g in changes.items()}
    if piece_bounds:
        functions = np.array([fine[:, -m:], fine[:, -m:]-coarse[:, -4:] @ B.T,
                              *(g[:, -m:] for g in changes.values())])
        plate = piece_range(pieces, plate_plane, functions)
        shoe = float((fine[:, :-m]*source[:, :-m]).sum())
        old = float((coarse[:, :-4]*q[:, :-4]).sum())
        extra.update(piece_refined_J=(plate[0]+shoe).tolist(),
                     piece_change_J=(plate[1]+(shoe-old)).tolist())
        for i, (name, g) in enumerate(changes.items(), 2):
            term = (g[:, :-m]*source[:, :-m]).sum()
            extra["effects"][name]["piece_J"] = (plate[i]+term).tolist()
    return dict(**extra, work_J=case["work_J"], coarse_J=before, refined_J=after,
                coarse_radius_J=sum(support(v, w) for v, w in zip(coarse, r, strict=True)),
                refined_radius_J=radius(fine[:, -m:]), change_J=after-before,
                shared_radius_J=shared,
                restriction_J=float(abs(source @ P-q).max()), restriction_W_K=defect)


def study(paths, depth=(2, 2), plane=2, consistent=False, plate_plane=1, piece_bounds=False,
          mixed=False, time_group=None, thermal_capture=None, piece_capture=None, **kwargs):
    if type(mixed) is not bool:
        raise ValueError("boolean mixed control required")
    if (type(piece_bounds) is not bool or type(plate_plane) is not int or plate_plane < 1
            or type(plane) is not int or plane < 1 or len(depth) != 2
            or any(type(k) is not int or k < 1 for k in depth)
            or type(consistent) is not bool or kwargs.get("contrast")):
        raise ValueError("positive mesh counts, boolean capacity choice and one contact law required")
    if time_group is not None:
        bins = kwargs.get("bins", 4)
        if (type(time_group) is not int or time_group < 2 or type(bins) is not int
                or bins%time_group or any(len(rows)<3 or 2*bins%((len(rows)-1)*time_group)
                                           for rows in paths.values())):
            raise ValueError("group of at least two bins must fit evenly in each motion leg")
    capture = {}
    records = {} if plate_plane > 1 or piece_bounds or piece_capture is not None else None
    data = compare(paths, capture=capture, plate_capture=records, **kwargs)
    if piece_capture is not None:
        piece_capture.update(records)
    cases = {name: evaluate(paths[name], case, capture[name], data["bins"], data["order"],
                            depth, plane, consistent, plate_plane, records[name] if records else None,
                            piece_bounds, mixed, time_group,
                            None if thermal_capture is None else thermal_capture.setdefault(name, {}))
             for name, case in data.pop("cases").items()}
    pairs = []
    for pair in data.pop("pairs"):
        path, ref = pair["path"], pair["reference"]
        a, b = cases[path], cases[ref]
        row = dict(path=path, reference=ref)
        for key in ("coarse", "refined", "change"):
            field = key+"_J"
            radius = ("shared" if key == "change" else key)+"_radius_J"
            row[key] = dict(value_J=a[field]-b[field], radius_J=a[radius]+b[radius])
        if piece_bounds:
            for field in ("piece_refined_J", "piece_change_J"):
                row[field] = np.subtract(a[field], b[field][::-1]).tolist()
        if mixed or time_group is not None:
            row["effects"] = {}
            for name, u in a["effects"].items():
                v = b["effects"][name]
                delta = dict(value_J=u["value_J"]-v["value_J"],
                             radius_J=u["radius_J"]+v["radius_J"])
                if piece_bounds:
                    delta["piece_J"] = np.subtract(u["piece_J"], v["piece_J"][::-1]).tolist()
                row["effects"][name] = delta
        pairs.append(row)
    if time_group is not None:
        data["time_group"] = time_group
    if plate_plane > 1:
        data["plate_plane"] = plate_plane
    return dict(**data, plane=plane, depth=depth, consistent=consistent, cases=cases, pairs=pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--depth", type=int, nargs=2, default=(2, 2))
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--plate-plane", type=int, default=1)
    parser.add_argument("--time-group", type=int)
    parser.add_argument("--mixed", action="store_true")
    parser.add_argument("--piece-bounds", action="store_true")
    parser.add_argument("--consistent", action="store_true")
    parser.add_argument("--rule")
    parser.add_argument("--strip-order", type=int)
    parser.add_argument("--cuts-m", type=float, nargs="+", default=[])
    parser.add_argument("--axis", type=int, choices=(0, 1), default=0)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--order", type=int, default=4)
    parser.add_argument("--allocation", type=int, default=1)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    args = vars(parser.parse_args())
    with open(args.pop("paths"), encoding="utf-8") as stream:
        print(json.dumps(study(json.load(stream), **args), allow_nan=False))
