"""Sample contact tractions on one material partition throughout rocking."""
import json
import math

import numpy as np

from os_physics.shear_ramp import advance, _on_disk
from os_physics.surface_contact import _interior


class Traction:
    """Fixed rule with one committed Coulomb state per material point."""

    def __init__(self, yz, faces, fronts, level, mu, stiffness):
        from .shoe_strip_ramp import _pieces

        cuts = np.asarray(fronts)
        if (cuts.ndim != 2 or not len(cuts) or cuts.shape[1] != len(yz)
                or not 0 <= mu < math.inf or not 0 < stiffness < math.inf
                or not np.isfinite(cuts).all() or type(level) is not int or level < 0):
            raise ValueError("finite cut fields and nonnegative level required")
        rule = _interior(level)
        weights, shapes = [], []
        for face in faces:
            area = abs(np.linalg.det(yz[face[1:]]-yz[face[0]]))/2
            for tri in _pieces(cuts[:, face]):
                w = area*abs(np.linalg.det(tri))/len(rule)
                if not w:
                    continue
                weights.extend([w]*len(rule))
                shape = np.zeros((len(rule), len(yz)))
                shape[:, face] = rule @ tri
                shapes.extend(shape)
        self.N = np.array(shapes)
        self.weight = np.array(weights)
        self.mu = mu
        self.k = stiffness
        self.old = None

    @classmethod
    def from_samples(cls, N, weight, mu, stiffness):
        """Use an internal quadrature rule already clipped to active contact."""
        law = cls.__new__(cls)
        law.N, law.weight, law.mu, law.k, law.old = N, weight, mu, stiffness, None
        return law

    def evaluate(self, pressure, trial, *, commit=False):
        p = self.N @ pressure
        t = self.N @ trial
        return self.sample(p, t, commit=commit)

    def sample(self, p, t, *, commit=False, partner=None):
        cap = self.mu*np.maximum(0., p)
        if self.old is None:
            stress = t.copy()
        else:
            before, previous, returned = self.old
            change = t-previous
            fresh = (before <= 0) & (p > 0)
            change[fresh] *= (p[fresh]/(p[fresh]-before[fresh]))[:, None]
            stress = change+returned
        radius = np.linalg.norm(stress, axis=1)
        outside = radius > cap
        stress[outside] *= (cap[outside]/radius[outside])[:, None]
        if self.old is not None:
            for i in np.flatnonzero(outside & (before > 0) & (cap > 0)):
                start = self.mu*before[i]
                s = returned[i]
                length = math.hypot(*s)
                if length > start:
                    s = _on_disk(s/length, start)
                stress[i] = advance(s, change[i], start, cap[i], self.k, work=False)["shear_Pa"]
        if commit:
            self.old = p, t, stress
        weighted = self.N.T*self.weight
        normal = weighted @ np.maximum(0., p)
        if partner is not None:
            partner["reaction_N"] = (partner["shape"].T @
                                     (self.weight[:, None]*np.column_stack([np.maximum(0., p), -stress])))
            partner["signed_Pa"] = p
            partner["trial_Pa"] = t
            partner["shear_Pa"] = stress
        return normal, dict(nodal_N=(weighted @ stress).tolist(),
                            force_N=(self.weight @ stress).tolist(),
                            closed_m2=float(self.weight[p > 0].sum()))


def audit(steps=2, force_level=0, level=0, work_limit_J=1e-12):
    from .shoe_strip_cross import partition
    from .shoe_strip_path import path

    if steps not in (1, 2) or type(steps) is not int or not 0 < work_limit_J < math.inf:
        raise ValueError("one or two steps and positive illustrative work threshold required")
    cuts = partition((1, 2), 1)
    cases = {}
    for name in ("dynamic", "fixed_shear", "fixed_both"):
        history = {}
        run = path(steps, 2//steps, force_level=force_level, level=level,
                   fronts=cuts, capture=history, force_fronts=None if name == "dynamic" else cuts,
                   sample_normal=name == "fixed_both", report_slip=True)
        row = history["live"][-1]
        cold, hot = run["trace"][0], run["trace"][-1]
        cases[name] = dict(delta_slip_chord_m=hot["face_mean_slip_chord_m"]-cold["face_mean_slip_chord_m"],
                           trace=run["trace"], converged=run["converged"],
                           delta_force_N=run["delta_force_N"], delta_work_J=run["delta_work_J"],
                           residual_N=row["residual_N"][-1],
                           exceeds=(abs(run["delta_work_J"]) > work_limit_J
                                    if run["converged"] else None))
        if name != "dynamic":
            cases[name].update(samples=row["samples"], normal_error_N=row["normal_error_N"],
                               normal_nodal_L1_N=row["normal_nodal_L1_N"])
    changes = [abs(r["delta_work_J"]) for r in cases.values() if r["converged"]]
    return dict(steps=steps, level=level, force_level=force_level, work_limit_J=work_limit_J,
                sampled_range_J=[min(changes), max(changes)] if changes else None, cases=cases)


if __name__ == "__main__":
    for k in (0, 1):
        print(json.dumps(audit(force_level=k), allow_nan=False), flush=True)
