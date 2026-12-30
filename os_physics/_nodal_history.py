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
        if values[:, ~active].any():
            raise ValueError("nodal_loads must vanish on fixed DOFs, support reactions are not solved")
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
