"""Piecewise linear nodal force histories for translating solid models."""
import numpy as np

from .frame import _array, _indices


class NodalLoads:
    """Keep the time table narrow even when only a few mesh vertices are loaded."""

    def __init__(self, spec, times_s, grid, n, free):
        if not isinstance(spec, dict) or spec.keys() != {"nodes", "forces_N"}:
            raise ValueError("nodal_loads requires nodes and forces_N")
        ids = _indices(spec["nodes"], n, "nodal_loads nodes")
        if not len(ids) or len(np.unique(ids)) != len(ids):
            raise ValueError("provide nonempty unique nodal_loads nodes")
        shape = (len(times_s), len(ids), 3)
        values = _array(spec["forces_N"], shape, "nodal_loads forces_N").reshape(len(times_s), -1)
        dofs = (3*ids[:, None]+np.arange(3)).ravel()
        index = np.full(3*n, -1, dtype=int)
        index[free] = np.arange(len(free))
        rows = index[dofs]
        active = rows >= 0
        self.fixed_dofs = dofs[~active]
        if len(grid) != len(times_s):
            # Calibrated acceleration logs can insert extra integration knots.
            values = np.column_stack([np.interp(grid, times_s, column) for column in values.T])
        self.nodes = ids
        self.rows = rows[active]
        self.values = values
        self.active = active

    def record(self):
        return dict(nodes=self.nodes.tolist(), forces_N=self.values.reshape(len(self.values), -1, 3).tolist())

    def project(self, modes):
        return self.values[:, self.active] @ modes[self.rows]

    def add(self, i, force):
        force[self.rows] += self.values[i, self.active]


class SupportReactions:
    """Recover selected support-on-solid forces from constrained equilibrium rows."""

    def __init__(self, nodes, xyz, free, K, M, loads, truncated=False):
        n = len(xyz)
        fixed = np.ones(3*n, dtype=bool)
        fixed[free] = False
        if nodes is None:
            nodes = np.flatnonzero(fixed.reshape(n, 3).any(axis=1))
        ids = _indices(nodes, n, "support_nodes")
        dofs = 3*ids[:, None] + np.arange(3)
        self.mask = fixed[dofs]
        if not len(ids) or len(set(ids)) != len(ids) or not self.mask.any(axis=1).all():
            raise ValueError("support_nodes requires distinct nodes with at least one fixed DOF")
        rows = dofs[self.mask]
        self.xyz = np.asarray(xyz, float)[ids]
        self.k = K[rows][:, free]
        self.m = M[rows][:, free]
        self.rigid = M[rows] @ np.tile(np.eye(3), (n, 1))
        self.loads = loads
        if loads is not None:
            _, self.into, loaded = np.intersect1d(rows, loads.fixed_dofs, return_indices=True)
            self.columns = np.flatnonzero(~loads.active)[loaded]
        self.result = dict(nodes=ids.tolist(), fixed_xyz=self.mask.tolist(), truncated=truncated,
                           forces_N=[], resultant_N=[], moment_Nm=[])

    def append(self, i, base, u, v, acc, a, b):
        # Absolute inertia, relative Rayleigh damping and elastic internal forces.
        r = self.rigid @ base + self.m @ (acc + a*v) + self.k @ (u + b*v)
        if self.loads is not None:
            r[self.into] -= self.loads.values[i, self.columns]
        forces = np.zeros(self.mask.shape)
        forces[self.mask] = r
        total = forces.sum(axis=0)
        moment = np.cross(self.xyz, forces).sum(axis=0)
        if not (np.isfinite(r).all() and np.isfinite([total, moment]).all()):
            raise ValueError("nonfinite support reactions, check dynamic scales")
        self.result["forces_N"].append(forces.tolist())
        self.result["resultant_N"].append(total.tolist())
        self.result["moment_Nm"].append(moment.tolist())


def reactions(nodes, xyz, free, K, M, loads, truncated=False):
    if nodes is None and (loads is None or not loads.values[:, ~loads.active].any()):
        return None
    return SupportReactions(nodes, xyz, free, K, M, loads, truncated)
