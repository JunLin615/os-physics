"""Loaded fixture mode overlap with an exactly nested P2 displacement field."""
import argparse
from itertools import combinations
import json

import numpy as np

from .fixture_damping import fit
from .fixture_live import study
from .fixture_transfer import SIZE, basis, reverse_layers


def prolong(source, receiver):
    """Interpolate the coarse P2 modes at every fine P2 node, retaining global axes."""
    counts = np.array(source["counts"])
    factor, rem = np.divmod(receiver["counts"], counts)
    if (np.any(rem) or len(set(factor)) != 1 or factor[0] < 1
            or source["reverse_z"] != receiver["reverse_z"]):
        raise ValueError("expected the same orientation and uniform nested refinement")
    xyz = np.asarray(receiver["nodes"])
    points = np.vstack((xyz, xyz[receiver["edges"]].mean(axis=1)))
    if source["reverse_z"]:
        points[:, 2] = SIZE[2]-points[:, 2]
    rows = basis(points, counts, "P1")
    ids = rows.indices.reshape(-1, 4)
    if source["reverse_z"]:
        ids = reverse_layers(counts)[ids]
    weights = rows.data.reshape(-1, 4)
    data = source["vectors"]
    u = data.reshape(-1, 3, data.shape[1])
    result = np.einsum("ni,nijk->njk", weights*(2*weights-1), u[ids])
    lookup = {tuple(edge): k+len(source["nodes"]) for k, edge in enumerate(source["edges"])}
    for a, b in combinations(range(4), 2):
        mid = [lookup[tuple(sorted(pair))] for pair in ids[:, [a,b]]]
        result += (4*weights[:, a]*weights[:, b])[:, None, None]*u[mid]
    return result.reshape(-1, data.shape[1])


def overlap(source, receiver):
    """Give all squared mass overlaps. Do not force an individual correspondence."""
    if source["density"] != receiver["density"]:
        raise ValueError("the two mass normalizations must use the same density")
    u = prolong(source, receiver)
    v = receiver["vectors"]
    mass = receiver["mass"]
    gram = u.T @ (mass @ u)
    other = v.T @ (mass @ v)
    cross = u.T @ (mass @ v)
    mac = cross**2/np.outer(np.diag(gram), np.diag(other))
    return dict(mac=mac.tolist(), retained_projection=(cross**2).sum(axis=1).tolist(),
                principal_cosines=np.linalg.svd(cross, compute_uv=False).tolist(),
                coarse_gram_error=np.max(abs(gram-np.eye(len(gram)))),
                fine_gram_error=np.max(abs(other-np.eye(len(other)))))


def compare(modes, ratios, count=6, *, reverse_z=False):
    result = {}
    fields = []
    for factor, name in ((1, "base"), (2, "refined")):
        run = study("P1", 2, 2, factor, factor, reverse_z=reverse_z, trilinear=True,
                    heater_W=1.e-5, include_temperature=True, cut_order=12)
        field = {}
        fields.append(field)
        result[name] = fit(run, modes, ratios, count, shapes=field)
    if all(fields):
        result.update(overlap(*fields))
        base = result["base"]
        if "unresolved" not in base:
            fine = fields[1]
            drag = base["alpha_per_s"]+base["beta_s"]*np.diag(fine["bulk_modal"])
            result["held_parameters_ratio"] = (drag/(2*fine["omega"])).tolist()
    else:
        result["unresolved"] = "missing modal fields"
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--modes", type=int, nargs=2, required=True)
    p.add_argument("--ratios", type=float, nargs=2, required=True)
    p.add_argument("--count", type=int, default=6)
    p.add_argument("--reverse-z", action="store_true")
    args = p.parse_args()
    print(json.dumps(dict(reverse_z=args.reverse_z, **compare(**vars(args))), allow_nan=False))
