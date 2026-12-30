"""Independent axial contacts pushing on one translating and rotating crosshead."""
import math

import numpy as np
from scipy.optimize import nnls


def _positive(x):
    return type(x) in (int, float) and math.isfinite(x) and x > 0


def _vector(values, name):
    if not isinstance(values, list) or not values or not all(
            type(x) in (int, float) and math.isfinite(x) for x in values):
        raise ValueError(f"expected finite {name} list")
    return np.array(values, float)


class Crosshead:
    """Linear compliance of a guided head with a torsion spring at the origin."""
    def __init__(self, offset_m, local_N_m, support_N_m, torsion_Nm_rad):
        self.x = _vector(offset_m, "offset_m")
        self.k = _vector(local_N_m, "local_N_m")
        if (len(self.k) != len(self.x) or min(self.k) <= 0 or not _positive(support_N_m)
                or not _positive(torsion_Nm_rad)):
            raise ValueError("require positive springs and matching offset and stiffness counts")
        self.support = support_N_m
        self.torsion = torsion_Nm_rad
        self.H = np.diag(1/self.k)+1/self.support+np.outer(self.x, self.x)/self.torsion
        self.factor = np.linalg.cholesky(self.H)

    def balance(self, free):
        """Minimize F.H.F/2 - free.F over nonnegative forces, with unit scaling."""
        rhs = np.linalg.solve(self.factor, free)
        scale = np.linalg.norm(rhs, np.inf)
        if not scale:
            return np.zeros_like(free)
        return nnls(self.factor.T/np.max(self.factor), rhs/scale)[0]*(scale/np.max(self.factor))

    def report(self, free, forces):
        shift = float(forces.sum()/self.support)
        tilt = float((forces@self.x)/self.torsion)
        clearance = self.H@forces-free
        return dict(compression_N=forces.tolist(), translation_m=shift, rotation_rad=tilt,
                    head_travel_m=(shift+self.x*tilt).tolist(),
                    signed_slack_m=clearance.tolist(), free_overlap_m=free.tolist(),
                    residual_m=float(np.max(np.abs(np.minimum(clearance, forces/self.k)))),
                    spring_energy_J=float(.5*(forces@(self.H@forces))))


def solve(*, source, offset_m, local_N_m, support_N_m, torsion_Nm_rad, free_overlap_m, overlap_modes_m=None, overlap_sweep_m=None,
          overlap_plane_m=None, branch_limit=4096, audit_balance=False, plane_search="enumerate"):
    """Positive overlap closes a stop. Local stiffness includes axial rod compliance."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe the support and free overlap source")
    if type(audit_balance) is not bool:
        raise ValueError("audit_balance requires a boolean")
    head = Crosshead(offset_m, local_N_m, support_N_m, torsion_Nm_rad)
    free = _vector(free_overlap_m, "free_overlap_m")
    if len(free) != len(head.x):
        raise ValueError("give one free overlap per stop")
    forces = head.balance(free)
    result = dict(source=source, **head.report(free, forces))
    if audit_balance:
        from ._crosshead_exact import audit
        result["frozen_balance"] = audit(head, result)
    if overlap_modes_m is not None:
        from ._crosshead_margin import margin
        result["contact_margin"] = margin(head, free, forces, overlap_modes_m)
    if overlap_sweep_m is not None:
        from ._crosshead_margin import sweep
        direction = _vector(overlap_sweep_m, "overlap_sweep_m")
        if len(direction) != len(free):
            raise ValueError("give a signed sweep increment for each stop")
        result["sweep"] = sweep(head, free, direction)
    if plane_search != "enumerate" and overlap_plane_m is None:
        raise ValueError("plane_search requires overlap_plane_m")
    if overlap_plane_m is not None:
        from ._crosshead_margin import plane
        result["plane"] = plane(head, free, overlap_plane_m, branch_limit, plane_search)
    return result
