"""Direct P2 conduction and matched-face thermal contact on affine tetrahedra."""
from collections import Counter
from itertools import combinations
from math import factorial, prod

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


def _moments(n):
    # Each shape function is a sum of barycentric monomials.
    basis = [[(2, (i, i)), (-1, (i,))] for i in range(n)]
    basis.extend([[(4, edge)] for edge in combinations(range(n), 2)])

    def mean(indices):
        return (factorial(n-1)*prod(factorial(m) for m in Counter(indices).values())
                / factorial(n-1+len(indices)))

    mass = np.array([[sum(a*b*mean(i+j) for a, i in p for b, j in q)
                      for q in basis] for p in basis])
    mixed = np.array([[sum(a*mean(i+(k,)) for a, i in p)
                       for k in range(n)] for p in basis])
    return mass, mixed


def _operators(nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
               fluxes, baths, contacts, generation_W_m3, capacity_J_m3K):
    x = np.asarray(nodes_m, float)
    cells = np.asarray(tetrahedra)
    mat = np.asarray(material_ids)
    k = np.asarray(conductivity_W_mK, float)
    if (x.ndim != 2 or x.shape[1] != 3 or not np.isfinite(x).all()
            or cells.ndim != 2 or cells.shape[1] != 4 or cells.dtype.kind not in 'iu'
            or not len(cells) or not np.array_equal(np.unique(cells), np.arange(len(x)))
            or mat.shape != (len(cells),) or mat.dtype.kind not in 'iu' or min(mat) < 0
            or k.ndim != 1 or max(mat) >= len(k) or not np.isfinite(k).all()
            or min(k) <= 0 or not 0 < reference_K < np.inf):
        raise ValueError("check mesh, positive conductivity per material and reference_K")
    jac = x[cells[:, 1:]]-x[cells[:, :1]]
    vol = np.linalg.det(jac)/6
    if min(vol) <= 0:
        raise ValueError("positive tetrahedra required")
    edges = sorted({tuple(sorted(e)) for c in cells for e in combinations(c, 2)})
    ids = {e: i for i, e in enumerate(edges, len(x))}
    size = len(x)+len(edges)
    boundary = Counter(tuple(sorted(f)) for c in cells for f in combinations(c, 3))

    def expand(rows):
        return np.array([list(row)+[ids[tuple(sorted(e))] for e in combinations(row, 2)]
                         for row in rows])

    def patch(faces):
        f = np.asarray(faces)
        if (f.ndim != 2 or f.shape[1] != 3 or not len(f) or f.dtype.kind not in 'iu'
                or any(boundary[tuple(sorted(row))] != 1 for row in f)
                or len(np.unique(np.sort(f, axis=1), axis=0)) != len(f)):
            raise ValueError("give distinct exterior triangular faces")
        a, b, c = x[f].transpose(1, 0, 2)
        return expand(f), np.linalg.norm(np.cross(b-a, c-a), axis=1)/2

    def assemble(dofs, local):
        i, j = np.broadcast_arrays(dofs[:, :, None], dofs[:, None, :])
        return coo_matrix((local.ravel(), (i.ravel(), j.ravel())), shape=(size, size)).tocsr()

    dofs = expand(cells)
    mass, mixed = _moments(4)
    surface, _ = _moments(3)
    weights = np.r_[np.zeros(3), np.ones(3)/3]
    inv = np.linalg.inv(jac).transpose(0, 2, 1)
    grad = np.concatenate((-inv.sum(axis=1, keepdims=True), inv), axis=1)
    # Four symmetric points integrate gradient products exactly.
    local = np.zeros((len(cells), 10, 10))
    for w in np.eye(4)/np.sqrt(5)+(1-1/np.sqrt(5))/4:
        edge_grad = np.stack([4*(w[i]*grad[:, j]+w[j]*grad[:, i])
                              for i, j in combinations(range(4), 2)], axis=1)
        B = np.concatenate(((4*w-1)[:, None]*grad, edge_grad), axis=1)
        local += B @ B.transpose(0, 2, 1)/4
    K = assemble(dofs, local*(vol*k[mat])[:, None, None])
    rhs = np.zeros(size)
    power = np.broadcast_to(generation_W_m3, vol.shape)*vol
    np.add.at(rhs, dofs, power[:, None]*mass.sum(axis=1))
    for spec in fluxes:
        if set(spec) != {"faces", "inward_W_m2"}:
            raise ValueError("flux needs faces and inward_W_m2")
        f, area = patch(spec["faces"])
        np.add.at(rhs, f, area[:, None]*weights*spec["inward_W_m2"])
    input_W = float(rhs.sum())
    links = []
    for joined, specs in ((False, baths), (True, contacts)):
        for spec in specs:
            if set(spec) != {"faces", "h_W_m2K", "other" if joined else "bath_K"}:
                raise ValueError("give faces, h_W_m2K and bath_K or matched other")
            f, area = patch(spec["faces"])
            h = spec["h_W_m2K"]
            if not 0 < h < np.inf:
                raise ValueError("positive conductance required")
            g = area*h
            if joined:
                other, _ = patch(spec["other"])
                if (other.shape != f.shape or np.intersect1d(f, other).size
                        or not np.array_equal(x[f[:, :3]], x[other[:, :3]])):
                    raise ValueError("match distinct coincident vertices in corresponding order")
                jump = np.block([[surface, -surface], [-surface, surface]])
                K += assemble(np.hstack((f, other)), g[:, None, None]*jump)
                links.append((f, other, g))
            else:
                if not 0 < spec["bath_K"] < np.inf:
                    raise ValueError("positive bath_K required")
                K += assemble(f, g[:, None, None]*surface)
                bath = spec["bath_K"]-reference_K
                np.add.at(rhs, f, g[:, None]*weights*bath)
                links.append((f, bath, g))
    if not np.isfinite(rhs).all():
        raise ValueError("finite heat input required")
    M = None
    if capacity_J_m3K is not None:
        capacity = np.asarray(capacity_J_m3K, float)
        if capacity.shape != k.shape or not np.isfinite(capacity).all() or min(capacity) <= 0:
            raise ValueError("positive material capacities required")
        M = assemble(dofs, (vol*capacity[mat])[:, None, None]*mass)
    return K, M, rhs, links, dofs, edges, mass, mixed, weights, input_W


def solve(nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
          fluxes=(), baths=(), contacts=(), generation_W_m3=0.,
          times_s=None, initial_K=None, capacity_J_m3K=None):
    """Constant loads and conductances. Return temperatures and solid.solve moments."""
    K, M, rhs, links, dofs, edges, mass, mixed, weights, input_W = _operators(
        nodes_m, tetrahedra, material_ids, conductivity_W_mK, reference_K,
        fluxes, baths, contacts, generation_W_m3, capacity_J_m3K)
    size = len(rhs)
    if times_s is None:
        if not baths or initial_K is not None or capacity_J_m3K is not None:
            raise ValueError("steady conduction requires baths and no transient inputs")
        from scipy.sparse.csgraph import connected_components
        count, labels = connected_components(K, directed=False)
        if len(np.unique(labels[np.concatenate([f.ravel() for f, _, _ in links[:len(baths)]])])) < count:
            raise ValueError("each connected component needs a bath")
        times = [None, None]
    else:
        times = np.asarray(times_s, float)
        if (times.ndim != 1 or len(times) < 2 or not np.isfinite(times).all()
                or min(np.diff(times)) <= 0 or M is None
                or initial_K is None or not 0 < initial_K < np.inf):
            raise ValueError("increasing times, material capacities and uniform positive initial_K required")
        d = np.full(size, initial_K-reference_K)
    history = []
    for start, end in zip(times, times[1:]):
        stored = 0.
        if end is None:
            d = spsolve(K, rhs)
        else:
            A = M/(end-start)
            previous = d
            d = spsolve(K+A, rhs+A @ previous)
            stored = float((A @ (d-previous)).sum())
        if not np.isfinite(d).all() or min(d)+reference_K <= 0:
            raise ValueError("unresolved or nonpositive nodal temperature")
        flow = [float(g @ ((d[f]-(d[b] if isinstance(b, np.ndarray) else b)) @ weights))
                for f, b, g in links]
        history.append(dict(time_s=end, bath_W=flow[:len(baths)], contact_W=flow[len(baths):],
                            storage_W=stored, imbalance_W=input_W-stored-sum(flow[:len(baths)])))
    values = d[dofs]
    means = values @ mass.sum(axis=1)
    centered = values-means[:, None]
    covariance = centered @ mixed
    covariance -= covariance.mean(axis=1, keepdims=True)
    return dict(reference_K=reference_K, input_W=input_W, history=history,
                temperature_K=(reference_K+d[:len(nodes_m)]).tolist(), mid_edges=np.array(edges).tolist(),
                mid_temperature_K=(reference_K+d[len(nodes_m):]).tolist(),
                moments=dict(cell_mean_K=means.tolist(), cell_covariance_K=covariance.tolist(),
                             cell_variance_K2=((centered @ mass)*centered).sum(axis=1).tolist()))
