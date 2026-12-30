"""Resolved stress extrema on the thermal/mechanical tetrahedral overlay."""
from itertools import combinations

import numpy as np

from . import solid


def _invariants(stress):
    tensor = stress[:, [[0, 3, 5], [3, 1, 4], [5, 4, 2]]]
    principal = np.linalg.eigvalsh(tensor)
    normal = stress[:, :3]
    diff = normal-np.roll(normal, 1, axis=1)
    vm = np.sqrt(.5*(diff**2).sum(axis=1)+3*(stress[:, 3:]**2).sum(axis=1))
    return principal[:, 0], principal[:, 2], vm


def resolve(mesh, options, fields, pieces):
    cells = mesh["tetrahedra"]
    xyz = np.asarray(mesh["nodes_m"], float)
    u = np.asarray(fields["displacement_m"])
    mids = {tuple(edge): value for edge, value in
            zip(fields.get("mid_edges", []), fields.get("mid_displacement_m", []), strict=True)}
    results = []
    gap = 0.
    for j, ids in enumerate(cells):
        if not pieces[j]:
            raise ArithmeticError("missing stress volume")
        nodes = xyz[list(ids)]
        material = dict(options["materials"][options["material_ids"][j]])
        alpha, _ = solid._expansion(material)
        _, B, D, _, _ = solid._element(nodes, **material)
        disp = u[list(ids)]
        if mids:
            grad = B[:3].reshape(3, 4, 3).diagonal(axis1=0, axis2=2)
            B = solid._quadratic_B(grad, np.eye(4))
            disp = np.vstack((disp, [mids[tuple(sorted(p))] for p in combinations(ids, 2)]))
        strain = np.broadcast_to(B @ disp.ravel(), (4, 6))
        # The total stress is affine on each clipped piece. Component
        # extrema and convex peak criteria occur at its vertices.
        weights, bary, rise = zip(*pieces[j])
        coords = np.vstack(bary)
        stress = (coords @ strain-np.concatenate(rise)[:, None]*alpha) @ D.T
        mean = np.average(stress.reshape(-1, 4, 6).mean(axis=1), axis=0, weights=weights)
        gap = max(gap, float(abs(mean-fields["stress_Pa"][j]).max()))
        lo, hi, vm = _invariants(stress)
        where = coords @ nodes

        def witness(values, k):
            return dict(value_Pa=float(values[k]), point_m=where[k].tolist(), stress_Pa=stress[k].tolist())

        results.append(dict(min_Pa=stress.min(axis=0).tolist(), max_Pa=stress.max(axis=0).tolist(),
                            principal_min=witness(lo, lo.argmin()), principal_max=witness(hi, hi.argmax()),
                            von_mises_max=witness(vm, vm.argmax())))
    return dict(cells=results, mean_difference_Pa=gap)
