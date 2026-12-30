"""Discrete observation adjoint for nested beam spaces and filtered exposures."""
import argparse
from fractions import Fraction
import json

import numpy as np
from scipy.linalg import cho_factor, cho_solve, expm

from .base_probe_continuum_clock import pulse
from .base_probe_ritz_integrals import analytic


def affine_lag(h, tau):
    """End lag and mean lag for an affine displacement over a unit step."""
    # Dimensionless time. Input is left displacement, change, initial lag.
    r = h/tau
    if not 0 < r < np.inf:
        raise ValueError("invalid step to lag ratio")
    operator = np.array([[0., 1., 0., 0.], [0., 0., 0., 0.],
                         [r, 0., -r, 0.], [0., 0., 1., 0.]])
    result = expm(operator)[2:, :3]
    if not np.isfinite(result).all():
        raise ArithmeticError("unresolved lag propagation")
    return result


def study(p=2, enriched=3, steps=4, tau=.005):
    if not all(type(i) is int and i > 0 for i in (p, enriched, steps)) or p >= enriched:
        raise ValueError("positive integer degrees p < enriched and steps required")
    if not 0 < tau < np.inf:
        raise ValueError("positive finite lag required")
    h = .001/steps
    filter_step = affine_lag(h, tau)
    b = h/(tau+h/2)
    M, K, load, read = (np.asarray(a, float) for a in analytic(enriched))
    B = M*(1+10*h)+K*(.00005*h+h*h/4)
    _, x, y, z = np.indices((3, 2*enriched, enriched+1, enriched+1)).reshape(4, -1)
    group = (x >= 2*p).astype(int)+2*((y > p) | (z > p))
    low = np.flatnonzero(group == 0)
    full = cho_factor(B)
    coarse = cho_factor(B[np.ix_(low, low)])
    times = np.arange(30*steps)
    weights = np.array([((times >= a*steps) & (times < c*steps))/((c-a)*steps)
                        for a, c in ((2, 9), (9, 30))]).T

    def forward(reduced):
        u, v = np.zeros((2, len(M)))
        lag = affine_state = 0.
        affine = np.zeros(2)
        output = np.zeros(2)
        residual = []
        for i, weight in enumerate(weights):
            drive = np.array(pulse(Fraction(2*i+1, 2000*steps)), float)
            rhs = M @ v-h/2*(K @ u+load[:, [0, 2]] @ drive)
            if reduced:
                w = np.zeros_like(u)
                w[low] = cho_solve(coarse, rhs[low])
                residual.append(rhs-B @ w)
            else:
                w = cho_solve(full, rhs)
            # Midpoint velocity w, displacement and lag are collocated.
            updated = (1-b)*lag+b*(read @ (u+h/2*w))
            output += weight*(lag+updated)/2
            affine_state, mean = filter_step @ [read @ u, h*(read @ w), affine_state]
            affine += weight*mean
            u, v, lag = u+h*w, 2*w-v, updated
        return output, residual, affine

    reference, _, high_affine = forward(False)
    trial, residual, low_affine = forward(True)
    # Reverse the two end/mean lag maps together. Columns act on the
    # left displacement, its increment and the incoming lag respectively.
    maps = np.array([[[b, b/2, 1-b], [b/2, b/4, 1-b/2]], filter_step])
    du, dv = np.zeros((2, len(M), 4))
    dl = np.zeros((2, 2))
    parts = np.zeros((4, 2, 2))
    for weight, defect in zip(weights[::-1], residual[::-1], strict=True):
        weights_back = np.stack((dl, np.broadcast_to(weight, dl.shape)), axis=1)
        left, change, dl = np.einsum("frc,frw->cfw", maps, weights_back)
        dual = cho_solve(full, h*du+2*dv+h*np.outer(read, change))
        for j in range(4):
            parts[j] += (defect[group == j] @ dual[group == j]).reshape(2, 2)
        du, dv = du+np.outer(read, left)-h/2*(K.T @ dual), M.T @ dual-dv

    def grouped(values):
        return dict(zip(("retained", "axial", "section", "mixed"), values.tolist()))

    midpoint, affine = parts.transpose(1, 0, 2)
    return dict(p=p, enriched=enriched, steps_per_ms=steps, tau_s=tau,
                trial_m=trial.tolist(), enriched_m=reference.tolist(),
                trial_lag_shift_m=(low_affine-trial).tolist(),
                enriched_lag_shift_m=(high_affine-reference).tolist(),
                affine_correction_m=(high_affine-low_affine).tolist(),
                correction_m=(reference-trial).tolist(),
                contributions_m=grouped(midpoint),
                affine_contributions_m=grouped(affine),
                lag_interaction_m=grouped(affine-midpoint),
                affine_closure_m=(high_affine-low_affine-affine.sum(axis=0)).tolist(),
                closure_m=(reference-trial-midpoint.sum(axis=0)).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, default in (("p", 2), ("enriched", 3), ("steps", 4), ("tau", .005)):
        parser.add_argument("--"+name, type=type(default), default=default)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
