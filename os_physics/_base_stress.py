"""Selected elastic stress histories on linear tetrahedra."""
import numpy as np

from .frame import _indices
from .solid import _element


class CellStress:
    """Recover stresses before the transient solver discards unobserved nodes."""

    def __init__(self, structure, stress_cells):
        cells = np.asarray(structure["tetrahedra"])
        ids = _indices(stress_cells, len(cells), "stress_cells")
        if not len(ids) or len(np.unique(ids)) != len(ids):
            raise ValueError("stress_cells requires nonempty unique tetrahedron indices")
        self.cells = cells[ids].astype(int)
        self.ids = ids
        self.dofs = (3*self.cells[:, :, None]+np.arange(3)).reshape(-1, 12)
        xyz = np.asarray(structure["nodes_m"], float)
        operators = []
        for i, nodes in zip(ids, self.cells, strict=True):
            material = structure["materials"][structure["material_ids"][i]]
            _, B, D, _, _ = _element(xyz[nodes], **material)
            operators.append(D @ B)
        self.operators = np.stack(operators)
        self.stress = []
        self.equivalent = []

    def append(self, relative):
        sigma = np.einsum("ijk,ik->ij", self.operators, relative[self.dofs])
        normal, shear = sigma[:, :3], sigma[:, 3:]
        differences = normal-np.roll(normal, 1, axis=1)
        vm = np.hypot.reduce(np.column_stack((differences/np.sqrt(2), shear*np.sqrt(3))), axis=1)
        if not np.isfinite(vm).all():
            raise ValueError("nonfinite cell stress, check load and material scales")
        self.stress.append(sigma.tolist())
        self.equivalent.append(vm.tolist())

    def result(self, times):
        vm = np.asarray(self.equivalent)
        peak = vm.argmax(axis=0)
        return dict(cells=self.ids.tolist(), tetrahedra=self.cells.tolist(),
                    components=["xx", "yy", "zz", "xy", "yz", "zx"],
                    stress_Pa=self.stress, von_mises_Pa=self.equivalent,
                    sampled_peak_Pa=vm[peak, np.arange(len(peak))].tolist(),
                    sampled_peak_time_s=times[peak].tolist())
