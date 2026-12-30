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


def slab_grid(depth, shoe, plane):
    if type(depth) is not int or depth < 1:
        raise ValueError("positive layer count required")
    # Concentrate the layers toward contact. The four surface corners
    # stay fixed, including the original diagonal.
    f = np.linspace(0., 1., depth+1)**2
    size = .02 if shoe else .001
    return mesh.solve([depth, plane, plane], [size, .01, .01], "slab",
                      axis_fractions={"x": 1-f[::-1] if shoe else f})


def body(yz, depth, shoe, consistent=False, plane=1):
    grid = slab_grid(depth, shoe, plane)
    x = np.array(grid["nodes_m"])
    nodes = np.unique(grid["faces"]["x+" if shoe else "x-"])
    if not np.array_equal(x[nodes, 1:], yz):
        raise ValueError("incompatible surface coordinates")
    cells = np.asarray(grid["tetrahedra"])
    K, _, C = assembly._conduction(x, cells, [0]*len(cells), np.array([10.]), [0., 1.], [1e6])
    if consistent:
        C = np.zeros((len(x), len(x)))
        for cell in cells:
            volume = abs(np.linalg.det(x[cell[1:]]-x[cell[0]]))/6
            C[np.ix_(cell, cell)] += (1+np.eye(4))*(1e6*volume/20)
    return C, K.toarray(), nodes


def spectral(C, K, ids, contact, dt, plate_size=4):
    """Cumulative shoe outflow per joule in each constant source bin."""
    # Reverse the bin dynamics from a zero terminal functional. The
    # time-integrated flow row and the end-state functional act on the
    # same modal source, with kernels phi2 and phi1 respectively.
    metric = np.diag(C) if C.ndim == 1 else C
    future = np.zeros(len(C))
    gains = []
    for G in contact[::-1]:
        A = K.copy()
        A[np.ix_(ids, ids)] += G
        rates, U = eigh(A, metric)
        z = -dt*rates
        phi1 = hyp1f1(1., 2., z)
        phi2 = .5*hyp1f1(1., 3., z)
        out = dt*G[:-plate_size].sum(axis=0) @ U[ids]
        terminal = future @ U
        gains.append(U[ids] @ (phi1*terminal+phi2*out))
        future = metric @ (U @ (np.exp(z)*terminal+phi1*out))
    return np.array(gains[::-1])


def evaluate(rows, case, bins, order, depths, capacities=False):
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
        if capacities:
            full_s = body(yz, shoe, True, True)[0]
            variants = {"shoe": (full_s, np.diag(cp))}
            if plate:
                full_p = body(yz, plate, False, True)[0]
                variants.update(plate=(np.diag(cs), full_p), both=(full_s, full_p))
            sensitivity = {}
            for key, blocks in variants.items():
                sensitivity[key] = spectral(block_diag(*blocks), block_diag(ks, kp),
                                            np.r_[ns, len(cs)+plate_nodes], contact, .001/bins)-gains
            if plate:
                sensitivity["interaction"] = (sensitivity["both"]-sensitivity["shoe"]
                                              -sensitivity["plate"])
            results[-1]["capacity_changes"] = {
                key: dict(change_J=float((v*q).sum()), shared_radius_J=radius(v))
                for key, v in sensitivity.items()}
            for key in variants:
                total = gains+sensitivity[key]
                results[-1]["capacity_changes"][key].update(
                    shoe_out_J=float((total*q).sum()), allocation_radius_J=radius(total))
        previous = gains
    return dict(work_J=case["work_J"], original_J=case["shoe_out_J"], depths=results)


def study(paths, depths, capacities=False, **kwargs):
    depths = list(depths)
    if not depths or kwargs.get("contrast") or type(capacities) is not bool:
        raise ValueError("require depth pairs and one contact law")
    row = compare(paths, **kwargs)
    result = {name: evaluate(paths[name], case, row["bins"], row["order"], depths, capacities)
              for name, case in row.pop("cases").items()}
    for pair in row.pop("pairs"):
        base = result[pair["reference"]]
        case = result[pair["path"]]
        for a, b in zip(base["depths"], case["depths"], strict=True):
            b.setdefault("contrasts", {})[pair["reference"]] = dict(
                change_J=b["shoe_out_J"]-a["shoe_out_J"],
                independent_radius_J=b["allocation_radius_J"]+a["allocation_radius_J"])
            if capacities:
                effects = {}
                for key, v in b["capacity_changes"].items():
                    u = a["capacity_changes"][key]
                    effects[key] = dict(change_J=v["change_J"]-u["change_J"],
                                        independent_radius_J=v["shared_radius_J"]+u["shared_radius_J"])
                    if "shoe_out_J" in v:
                        effects[key].update(path_difference_J=v["shoe_out_J"]-u["shoe_out_J"],
                                             path_radius_J=v["allocation_radius_J"]+u["allocation_radius_J"])
                b["contrasts"][pair["reference"]]["capacity_changes"] = effects
    row["cases"] = result
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths")
    parser.add_argument("--depth", dest="depths", type=int, nargs=2, action="append", required=True)
    parser.add_argument("--capacities", action="store_true")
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
