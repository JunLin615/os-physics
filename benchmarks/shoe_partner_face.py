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


def evaluate(rows, case, loads, bins, order, depth, plane, consistent):
    yz = np.asarray(rows[0]["yz_m"])
    if not np.array_equal(rows[0]["local_faces"], [[0, 1, 3], [0, 3, 2]]):
        raise ValueError("expected original diagonal")
    ref, P = chart(rows, plane)
    stride = 2*bins//(len(rows)-1)
    matrices = []
    refined = []
    defect = 0.
    for j in range(1, len(rows)):
        for i in range(stride):
            span = (i/stride, (i+1)/stride)
            G = .01*clipped(rows[:j+1], order, interval=span)
            H = .01*clipped(ref[:j+1], order, interval=span,
                            plate_faces=rows[0]["local_faces"])
            defect = max(defect, float(abs(P.T @ H @ P-G).max()))
            matrices.append(G)
            refined.append(H)
    ids = layout(rows)[-1]
    q, r = (np.array([h[key] for h in case["history"]])[:, ids]
            for key in ("source_J", "source_radius_J"))
    source = np.zeros((2*bins, len(P)))
    source[:, -4:] = q[:, -4:]
    for start, point, heat in loads:
        source[start:start+len(heat), :-4] += np.outer(heat, hat(point, plane))
    cp, kp, right = body(yz, depth[1], False, consistent)

    def response(points, n, contact):
        cs, ks, left = body(points, depth[0], True, consistent, plane=n)
        C = block_diag(cs, cp) if consistent else np.r_[cs, cp]
        return spectral(C, block_diag(ks, kp), np.r_[left, len(cs)+right], contact, .001/bins)

    coarse = response(yz, 1, matrices)
    fine = response(ref[0]["yz_m"], plane, refined)
    def radius(gain):
        return sum(support(v, w) for v, w in zip(gain[:, -4:], r[:, -4:], strict=True))

    before, after = float((coarse*q).sum()), float((fine*source).sum())
    return dict(work_J=case["work_J"], coarse_J=before, refined_J=after,
                coarse_radius_J=radius(coarse), refined_radius_J=radius(fine),
                change_J=after-before, shared_radius_J=radius(fine[:, -4:]-coarse[:, -4:]),
                restriction_J=float(abs(source @ P-q).max()), restriction_W_K=defect)


def study(paths, depth=(2, 2), plane=2, consistent=False, **kwargs):
    if (type(plane) is not int or plane < 1 or len(depth) != 2
            or any(type(k) is not int or k < 1 for k in depth)
            or type(consistent) is not bool or kwargs.get("contrast")):
        raise ValueError("positive mesh counts, boolean capacity choice and one contact law required")
    capture = {}
    data = compare(paths, capture=capture, **kwargs)
    cases = {name: evaluate(paths[name], case, capture[name], data["bins"], data["order"],
                            depth, plane, consistent)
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
        pairs.append(row)
    return dict(**data, plane=plane, depth=depth, consistent=consistent, cases=cases, pairs=pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--depth", type=int, nargs=2, default=(2, 2))
    parser.add_argument("--plane", type=int, default=2)
    parser.add_argument("--consistent", action="store_true")
    parser.add_argument("--rule")
    parser.add_argument("--strip-order", type=int)
    parser.add_argument("--cuts-m", type=float, nargs="+", default=[])
    parser.add_argument("--axis", type=int, choices=(0, 1), default=0)
    parser.add_argument("--bins", type=int, default=4)
    parser.add_argument("--allocation", type=int, default=1)
    parser.add_argument("--share", type=float, default=.8723134332533325)
    args = vars(parser.parse_args())
    with open(args.pop("paths"), encoding="utf-8") as stream:
        print(json.dumps(study(json.load(stream), **args), allow_nan=False))
