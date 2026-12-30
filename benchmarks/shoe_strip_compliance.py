"""Allow a backed elastic platen to deform under the rocking shoe."""
import json

import numpy as np

from os_physics import _sparse, mesh, solid


class Platen:
    """P1 block in the imposed motion frame, with its rear face clamped."""

    def __init__(self, yz, faces, counts, E_Pa, nu=.25, layers=1, alpha_per_K=0., sheet_n=None):
        if (type(layers) is not int or layers < 1 or not 0 < E_Pa < np.inf
                or not -1 < nu < .5):
            raise ValueError("check layer count and isotropic platen constants")
        g = mesh.solve([layers, *counts], [.001, .01, .01], "bench")
        self.nodes = np.unique(g["faces"]["x-"])
        rear = g["node_sets"]["x+"]
        x, self.K, _, self.free, records, _ = solid._assemble(
            g["nodes_m"], g["tetrahedra"], [dict(E_Pa=E_Pa, nu=nu)],
            [0]*len(g["tetrahedra"]), [3*i+j for i in rear for j in range(3)], "bench")
        local = np.searchsorted(self.nodes, g["faces"]["x-"])
        if (not np.array_equal(x[self.nodes, 1:], yz)
                or sorted(map(sorted, local)) != sorted(map(sorted, faces))):
            raise ValueError("mechanical contact requires matching platen trace")
        self.x = x
        self.rear = rear
        self.E_Pa, self.nu, self.layers = E_Pa, nu, layers
        self.solve = _sparse.factor(self.K[self.free][:, self.free], "check platen support")
        self.u = np.zeros_like(x)
        self.thermal = np.zeros(x.size)
        self.sheet = None
        if alpha_per_K:
            from .shoe_strip_expansion import Sheet
            self.sheet = Sheet(x, g["tetrahedra"], records, sheet_n, alpha_per_K)

    def residual(self, shoe_force):
        residual = (self.K @ self.u.ravel()-self.thermal).reshape(-1, 3)
        residual[self.nodes] += shoe_force
        return residual

    def correct(self, residual, relaxation):
        ids = self.free
        self.u.ravel()[ids] -= relaxation*self.solve(residual.ravel()[ids])

    def report(self, shoe_force):
        f = self.residual(shoe_force)
        reactions = f[self.rear]
        # Sum external forces and moments around the front centre.
        arm = self.x-[0., .005, .005]
        moment = np.cross(arm[self.rear], reactions).sum(axis=0)
        moment -= np.cross(arm[self.nodes], shoe_force).sum(axis=0)
        face = self.u[self.nodes]
        # Least-squares small rigid pose at the node centroid.
        rotation = np.linalg.lstsq(np.concatenate([
            np.cross(np.eye(3), r).T for r in arm[self.nodes]]),
            (face-face.mean(axis=0)).ravel(), rcond=None)[0]
        energy = (self.sheet.energy(self.u) if self.sheet else
                  float(.5*self.u.ravel() @ (self.K @ self.u.ravel())))
        return dict(E_Pa=self.E_Pa, nu=self.nu, layers=self.layers,
                    face_m=face.tolist(), centre_m=face.mean(axis=0).tolist(),
                    rotation_rad=rotation.tolist(), rear_N=reactions.sum(axis=0).tolist(),
                    defect_N=(reactions.sum(axis=0)-shoe_force.sum(axis=0)).tolist(),
                    defect_Nm=moment.tolist(), energy_J=energy,
                    residual_N=float(np.max(abs(f.ravel()[self.free]))))


def compare(E_Pa=7e9, layers=1, level=0, relaxation=.5, mechanical_iterations=80, alpha_per_K=0.):
    from .shoe_strip_cross import partition
    from .shoe_strip_path import path

    cuts = partition((1, 2), 1)
    history = {}
    platen = None if E_Pa is None else dict(E_Pa=E_Pa, layers=layers)
    if alpha_per_K:
        if platen is None:
            raise ValueError("expansion requires an elastic platen")
        platen.update(alpha_per_K=alpha_per_K)
    result = path(2, 1, force_level=0, level=level, fronts=cuts, capture=history,
                  force_fronts=cuts, report_slip=True, platen=platen,
                  relaxation=relaxation, mechanical_iterations=mechanical_iterations)
    return dict(platen=platen, relaxation=relaxation, mechanical_iterations=mechanical_iterations,
                trace=result["trace"], converged=result["converged"],
                delta_work_J=result["delta_work_J"], delta_force_N=result["delta_force_N"],
                live=[r.get("platen") for r in history["live"]],
                uncovered_J=sum(s["heat"]["uncovered_J"] for s in result["segments"]),
                uncovered_J_K=sum(s["heat"]["uncovered_J_K"] for s in result["segments"]))


if __name__ == "__main__":
    for E, layers in ((None, 1), (70e9, 1), (7e9, 1), (7e9, 2)):
        print(json.dumps(compare(E, layers), allow_nan=False), flush=True)
