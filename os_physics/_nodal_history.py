"""Transient and harmonic nodal forces for translating solid models."""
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
        if len(grid) != len(times_s):
            # Calibrated acceleration logs can insert extra integration knots.
            values = np.column_stack([np.interp(grid, times_s, column) for column in values.T])
        self._map(ids, n, free, values)

    def _map(self, ids, n, free, values):
        dofs = (3*ids[:, None]+np.arange(3)).ravel()
        index = np.full(3*n, -1, dtype=int)
        index[free] = np.arange(len(free))
        rows = index[dofs]
        active = rows >= 0
        self.fixed_dofs = dofs[~active]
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


class HarmonicLoads(NodalLoads):
    """One complex amplitude per node and component, shared by all frequencies."""

    def __init__(self, spec, frequencies, n, free):
        required = {"nodes", "forces_N"}
        if not isinstance(spec, dict) or not required <= spec.keys() <= required | {"forces_imag_N"}:
            raise ValueError("nodal_loads requires nodes, forces_N and optional forces_imag_N")
        ids = _indices(spec["nodes"], n, "nodal_loads nodes")
        if not len(ids) or len(np.unique(ids)) != len(ids):
            raise ValueError("provide nonempty unique nodal_loads nodes")
        shape = (len(ids), 3)
        real = _array(spec["forces_N"], shape, "nodal_loads forces_N")
        imag = _array(spec.get("forces_imag_N", np.zeros(shape)), shape, "nodal_loads forces_imag_N")
        if imag.any() and (frequencies == 0).any():
            raise ValueError("nonzero forces_imag_N requires positive drive_Hz")
        self._map(ids, n, free, (real + 1j*imag).reshape(1, -1))

    def record(self):
        f = self.values.reshape(-1, 3)
        return dict(nodes=self.nodes.tolist(), forces_N=f.real.tolist(), forces_imag_N=f.imag.tolist())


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
        forces = np.zeros(self.mask.shape, dtype=r.dtype)
        forces[self.mask] = r
        total = forces.sum(axis=0)
        moment = np.cross(self.xyz, forces).sum(axis=0)
        if not (np.isfinite(r).all() and np.isfinite([total, moment]).all()):
            raise ValueError("nonfinite support reactions, check dynamic scales")
        self.result["forces_N"].append(forces.tolist())
        self.result["resultant_N"].append(total.tolist())
        self.result["moment_Nm"].append(moment.tolist())

    def phasors(self):
        # Split complex samples for JSON once per sweep.
        fields = self.result.copy()
        for key in ("forces_N", "resultant_N", "moment_Nm"):
            name, unit = key.split("_")
            samples = np.asarray(fields.pop(key))
            fields[f"{name}_real_{unit}"] = samples.real.tolist()
            fields[f"{name}_imag_{unit}"] = samples.imag.tolist()
        return dict(support_reactions=fields)


def reactions(nodes, xyz, free, K, M, loads, truncated=False):
    if nodes is None and (loads is None or not loads.values[:, ~loads.active].any()):
        return None
    return SupportReactions(nodes, xyz, free, K, M, loads, truncated)
