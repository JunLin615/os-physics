"""Replay the same material heat deposits through two independent slab meshes."""
import argparse
import json

import numpy as np
from scipy.linalg import block_diag, eigh
from scipy.special import hyp1f1

from os_physics import assembly, mesh
from .shoe_partner_adjoint import support
from .shoe_partner_common_heat import compare
from .shoe_partner_temperature import clipped, layout


def body(yz, depth, shoe):
    if type(depth) is not int or depth < 1:
        raise ValueError("positive layer count required")
    # Concentrate the layers toward contact. The four surface corners
    # stay fixed, including the original diagonal.
    f = np.linspace(0., 1., depth+1)**2
    size = .02 if shoe else .001
    grid = mesh.solve([depth, 1, 1], [size, .01, .01], "slab",
                      axis_fractions={"x": 1-f[::-1] if shoe else f})
    x = np.array(grid["nodes_m"])
    nodes = np.unique(grid["faces"]["x+" if shoe else "x-"])
    if not np.array_equal(x[nodes, 1:], yz):
        raise ValueError("incompatible surface coordinates")
    cells = np.asarray(grid["tetrahedra"])
    K, _, C = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]), [0., 1.], [1e6])
    return C, K.toarray(), nodes


def spectral(C, K, ids, contact, dt):
    """Cumulative shoe outflow per joule in each constant source bin."""
    # Reverse the bin dynamics from a zero terminal functional. The
    # time-integrated flow row and the end-state functional act on the
    # same modal source, with kernels phi2 and phi1 respectively.
    future = np.zeros(len(C))
    gains = []
    for G in contact[::-1]:
        A = K.copy()
        A[np.ix_(ids, ids)] += G
        rates, U = eigh(A, np.diag(C))
        z = -dt*rates
        phi1 = hyp1f1(1., 2., z)
        phi2 = .5*hyp1f1(1., 3., z)
        out = dt*G[:4].sum(axis=0) @ U[ids]
        terminal = future @ U
        gains.append(U[ids] @ (phi1*terminal+phi2*out))
        future = C*(U @ (np.exp(z)*terminal+phi1*out))
    return np.array(gains[::-1])


def evaluate(rows, case, bins, order, depths):
    x, y, c, k, old = layout(rows)
    yz = np.asarray(rows[0]["yz_m"])
    if not np.array_equal(rows[0]["local_faces"], [[0, 1, 3], [0, 3, 2]]):
        raise ValueError("expected shoe diagonal from vertex 0 to 3")
    stride = 2*bins//(len(rows)-1)
    contact = [.01*clipped(rows[:j+1], order, interval=(i/stride, (i+1)/stride))
               for j in range(1, len(rows)) for i in range(stride)]
    q, r, ref = (np.array([h[key] for h in case["history"]])[:, old] for key in
                 ("source_J", "source_radius_J", "shoe_out_per_input"))
    def radius(g):
        return sum(support(a, b) for a, b in zip(g, r, strict=True))

    results = []
    previous = ref
    for shoe, plate in depths:
        cs, ks, ns = body(yz, shoe, True)
        if plate == 0 and type(plate) is int:
            cp, kp, plate_nodes = c[len(x):], k[len(x):, len(x):], old[-len(y):]-len(x)
        else:
            cp, kp, plate_nodes = body(yz, plate, False)
        gains = spectral(np.r_[cs, cp], block_diag(ks, kp), np.r_[ns, len(cs)+plate_nodes],
                         contact, .001/bins)
        delta = float(((gains-ref)*q).sum())
        bound = radius(gains-ref)
        results.append(dict(shoe=shoe, plate=plate, shoe_out_J=float((gains*q).sum()),
                            allocation_radius_J=radius(gains), change_J=delta,
                            shared_radius_J=bound,
                            from_previous_J=float(((gains-previous)*q).sum()),
                            previous_radius_J=radius(gains-previous),
                            max_gain_change=float(abs(gains-ref).max())))
        previous = gains
    return dict(work_J=case["work_J"], original_J=case["shoe_out_J"], depths=results)


def study(paths, depths, **kwargs):
    depths = list(depths)
    if not depths or kwargs.get("contrast"):
        raise ValueError("require depth pairs and one contact law")
    row = compare(paths, **kwargs)
    result = {name: evaluate(paths[name], case, row["bins"], row["order"], depths)
              for name, case in row.pop("cases").items()}
    for pair in row.pop("pairs"):
        base = result[pair["reference"]]
        case = result[pair["path"]]
        for a, b in zip(base["depths"], case["depths"], strict=True):
            b.setdefault("contrasts", {})[pair["reference"]] = dict(
                change_J=b["shoe_out_J"]-a["shoe_out_J"],
                independent_radius_J=b["allocation_radius_J"]+a["allocation_radius_J"])
    row["cases"] = result
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--depth", dest="depths", type=int, nargs=2, action="append", required=True)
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
