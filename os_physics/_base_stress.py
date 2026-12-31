"""Selected elastic stress histories and phasors on linear tetrahedra."""
import numpy as np

from .frame import _indices
from .solid import _element


class CellStress:
    """Recover stresses before the solver discards unobserved nodes."""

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

    def _fields(self, relative):
        sigma = np.einsum("ijk,ik->ij", self.operators, relative[self.dofs])
        normal, shear = sigma[:, :3], sigma[:, 3:]
        differences = normal-np.roll(normal, 1, axis=1)
        return sigma, np.column_stack((differences/np.sqrt(2), shear*np.sqrt(3)))

    def append(self, relative):
        sigma, weighted = self._fields(relative)
        vm = np.hypot.reduce(weighted, axis=1)
        if not np.isfinite(vm).all():
            raise ValueError("nonfinite cell stress, check load and material scales")
        self.stress.append(sigma.tolist())
        self.equivalent.append(vm.tolist())

    def _metadata(self):
        return dict(cells=self.ids.tolist(), tetrahedra=self.cells.tolist(),
                    components=["xx", "yy", "zz", "xy", "yz", "zx"])

    def result(self, times):
        vm = np.asarray(self.equivalent)
        peak = vm.argmax(axis=0)
        return dict(**self._metadata(), stress_Pa=self.stress, von_mises_Pa=self.equivalent,
                    sampled_peak_Pa=vm[peak, np.arange(len(peak))].tolist(),
                    sampled_peak_time_s=times[peak].tolist())


class HarmonicStress(CellStress):
    """Peak elastic equivalent stress of each independent, single-tone drive."""

    def append(self, relative):
        sigma, weighted = self._fields(relative)
        # von Mises stress is the norm of this matrix times [cos(wt), sin(wt)].
        # At DC all imaginary entries vanish and the same norm gives static stress.
        matrix = np.stack((weighted.real, -weighted.imag), axis=-1)
        if not np.isfinite(matrix).all():
            raise ValueError("nonfinite cell stress, check load and material scales")
        peak = np.linalg.svd(matrix, compute_uv=False)[:, 0]
        if not np.isfinite(peak).all():
            raise ValueError("nonfinite equivalent stress, check load and material scales")
        self.stress.append(sigma)
        self.equivalent.append(peak.tolist())

    def phasors(self, drive_Hz):
        sigma = np.asarray(self.stress)
        vm = np.asarray(self.equivalent)
        i = vm.argmax(axis=0)
        return dict(**self._metadata(), stress_real_Pa=sigma.real.tolist(),
                    stress_imag_Pa=sigma.imag.tolist(), cycle_peak_Pa=self.equivalent,
                    sampled_peak_Pa=vm[i, np.arange(len(i))].tolist(),
                    sampled_peak_Hz=drive_Hz[i].tolist())


def _preloaded_peak(static, increment, dc):
    """Maximize the norm of a translated ellipse in von Mises coordinates."""
    def weighted(s):
        return np.concatenate(((s[:3]-np.roll(s[:3], 1))/np.sqrt(2), s[3:]*np.sqrt(3)))

    origin = weighted(static)
    x, y = weighted(increment.real), weighted(-increment.imag)
    if dc:
        return float(np.linalg.norm(origin+x)), 0.
    # Differentiate half the squared norm of origin+x cos(t)+y sin(t).
    # Two overlapping tangent half-angle charts avoid roots at infinity.
    a, b = origin @ x, origin @ y
    c, d = y @ y-x @ x, x @ y
    candidates = [0., np.pi]
    for sign, offset in ((1, 0.), (-1, np.pi)):
        p, q = sign*a, sign*b
        polynomial = [d+q, 2*(c-p), -6*d, -2*(p+c), d-q]
        for root in np.polynomial.polynomial.polyroots(polynomial):
            # Including real parts of complex roots only adds feasible phases.
            if abs(root.real) <= 1.1:
                candidates.append(offset+2*np.arctan(root.real))
    phases = np.mod(candidates, 2*np.pi)
    values = origin+np.outer(np.cos(phases), x)+np.outer(np.sin(phases), y)
    norms = np.linalg.norm(values, axis=1)
    peak = norms.argmax()
    return float(norms[peak]), float(phases[peak])


def mount_stress(structure, stress_cells, preload, responses):
    stress = CellStress(structure, stress_cells)
    static = np.asarray(preload)[stress.ids]
    for row in responses:
        u = np.ravel(row["relative_real_m"])+1j*np.ravel(row["relative_imag_m"])
        sigma, _ = stress._fields(u)
        peaks, phases = zip(*(_preloaded_peak(s, z, row["drive_Hz"] == 0)
                              for s, z in zip(static, sigma, strict=True)))
        row["stress"] = dict(**stress._metadata(), preload_Pa=static.tolist(),
                             stress_real_Pa=sigma.real.tolist(), stress_imag_Pa=sigma.imag.tolist(),
                             total_peak_Pa=list(peaks), phase_rad=list(phases))
