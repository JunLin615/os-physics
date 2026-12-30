"""Linearize a synthetic untied coupon's first implicit iteration at each root."""
import argparse
import json

import numpy as np

from .shoe_face import study
from .shoe_folds import dense_coupon
from .shoe_tree import FAILURES


def iteration():
    mechanics, P, volume, H = dense_coupon(nodal=True)
    capacity = np.diag(1e6*(P.T @ volume))

    def apply(x, dt, tangent=False):
        stress, B, _, *derivatives = mechanics(x, nodal_tangent=tangent,
                                              flux_weight=20-x if tangent else None)
        midpoint = 300+.5*(P@x)
        work = P.T@(volume*2e-5*midpoint*stress)
        lhs = capacity+dt*(H+B)
        y = np.linalg.solve(lhs, dt*(B@np.full(8, 20.))-work)
        if not tangent:
            return y
        ds, dflux = derivatives
        # dB acts on the root's own driving temperatures, so this
        # derivative applies at a fixed point only.
        dw = P.T@((volume*2e-5)[:, None]*(midpoint[:, None]*ds+.5*stress[:, None]*P))
        return y, np.linalg.solve(lhs, dt*dflux-dw)

    return apply


def report(dt=2.5, perturbation=1e-4, probe=False):
    if not 0 < perturbation < 1.:
        raise ValueError("need a finite perturbation in (0, 1) K")
    apply = iteration()
    for i, trial in enumerate(study(dt)["trials"]):
        row = dict(seed=i, duration_s=dt, perturbation_K=perturbation)
        if "unresolved" in trial:
            row["production_unresolved"] = trial["unresolved"]
        if "end_K" not in trial:
            yield dict(row, unresolved=trial["unresolved"])
            continue
        try:
            x = np.array(trial["end_K"])-300
            y, J = apply(x, dt, True)
            row.update(fixed_error_K=float(max(abs(y-x))))
            if row["fixed_error_K"] > 1e-8:
                raise ArithmeticError("fixed-point substitution failed")
            fd = np.column_stack([(apply(x+h, dt)-apply(x-h, dt))/(2*perturbation)
                                  for h in perturbation*np.eye(8)])
            eigen, vectors = np.linalg.eig(J)
            index = np.argmax(abs(eigen))
            largest = eigen[index]
            row.update(jacobian_max_error=float(np.max(abs(fd-J))),
                       dominant=[float(largest.real), float(largest.imag)],
                       spectral_radius=float(max(abs(eigen))),
                       half_relaxed_radius=float(max(.5, max(abs(.5+.5*eigen)))),
                       one_step_gain=float(np.linalg.norm(J, 2)))
            if probe:
                from .shoe_face_replay import replay
                if largest.imag:
                    row["probe_unresolved"] = "complex leading direction"
                else:
                    direction = vectors[:, index].real
                    direction = direction/direction[np.argmax(abs(direction))]
                    row["direction"] = direction.tolist()
                    row["replays"] = [replay((300+x+h*direction).tolist(), 1, dt)
                                      for h in (-perturbation, perturbation)]
        except FAILURES as exc:
            row["unresolved"] = str(exc)
        yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--dt", type=float, default=2.5)
    parser.add_argument("--perturbation", type=float, default=1e-4)
    print(json.dumps(list(report(**vars(parser.parse_args()))), allow_nan=False))
