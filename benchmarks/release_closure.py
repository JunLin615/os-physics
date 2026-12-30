"""Free column expansion modulates thermal contact after separated travel."""
import json
import math

import numpy as np
from scipy.linalg import eigh, solve

from .release_modes import _layer
from .release_pressure import _operators, _release


def _gap(state, a, b, modes, divisions, travel_m, duration):
    # Independent diffusion in material coordinates. Translation commutes
    # with diffusion and is applied exactly, even for large traversals.
    result = np.empty_like(state)
    for j in range(modes+1):
        q = math.tau*j/.001
        for i, layer in enumerate((a, b)):
            K, M = _layer(layer, divisions, q)
            rates, V = eigh(K, M)
            cols = slice(i*len(K), (i+1)*len(K))
            field = state[modes+j, cols]
            coeff = V.T @ (M @ field)
            phase = 1j*q*travel_m*i
            evolved = V @ (np.exp(-rates*duration+phase)*coeff)
            result[modes+j, cols] = evolved
            result[modes-j, cols] = evolved.conj()
    return result


def compare(divisions=8, modes=4, steps=64, gap_travel_m=.0005, approach_m=-4e-12,
            alpha_K=(1e-5, 2e-5), samples=128, background=5000., slope=20000.,
            max_iterations=32, tolerance_Pa=1e-7):
    """Rejoin at fixed approach (+ compressive). h=background+slope*p/(1 MPa)."""
    if (not all(math.isfinite(x) for x in (approach_m, gap_travel_m, *alpha_K))
            or len(alpha_K) != 2 or type(samples) is not int or samples < 4*modes+1
            or type(max_iterations) is not int or max_iterations < 1
            or not 0 < tolerance_Pa < math.inf):
        raise ValueError("need finite parameters, positive iteration controls and >=4M+1 samples")
    released, a, b, first = _release(divisions, modes, steps, background, slope)
    duration = .001
    state = _gap(released, a, b, modes, divisions, gap_travel_m, duration)
    dt = duration/steps
    P, exchange, compliance, mass, front, _, _ = _operators(
        a, b, duration, 0., divisions, modes, dt)
    weights = mass.sum(axis=0)
    cols = slice(front[1])
    depth = weights*np.repeat(np.array(alpha_K)/[a[1], b[1]], divisions+1)
    angles = math.tau*np.arange(samples)/samples
    E = np.exp(-1j*np.outer(angles, np.arange(-modes, modes+1)))

    def storage(field):
        heat = weights*field[modes].real
        return np.array([heat[cols].sum(), heat[front[1]:].sum()])

    def pressure(field):
        expansion = (E @ (field @ depth)).real
        return 1e17*np.maximum(0., approach_m+expansion)

    joined = state[:, front].sum(axis=0).real
    previous = storage(state)
    gap_error = previous-first["storage_J_m2"]
    peak = np.zeros(2)
    worst = 0
    for j in range(steps):
        free = np.einsum("ijk,ik->ij", P, state)
        load = pressure(state)
        for count in range(1, max_iterations+1):
            h = background+slope*load/1e6
            H = E.conj().T @ (h[:, None]*E)/samples
            jump = solve(np.eye(len(P))+compliance[:, None]*H, free[:, 0]-free[:, front[1]])
            flux = H @ jump
            midpoint = free-exchange*flux[:, None]
            updated = pressure(midpoint)
            if np.max(abs(updated-load)) <= tolerance_Pa:
                break
            load = updated
        else:
            raise RuntimeError(f"unresolved recontact pressure at step {j}")
        worst = max(worst, count)
        state = 2*midpoint-state
        current = storage(state)
        peak = np.maximum(peak, abs(current-previous-dt*flux[modes].real*np.array([-1., 1.])))
        previous = current
    final = pressure(state)
    return dict(divisions=divisions, modes=modes, steps=steps, samples=samples,
                gap_travel_m=gap_travel_m, approach_m=approach_m, alpha_K=list(alpha_K),
                joined_origin_K=joined.tolist(), origin_K=state[:, front].sum(axis=0).real.tolist(),
                gap_defect_J_m2=gap_error.tolist(), max_step_defect_J_m2=peak.tolist(),
                storage_J_m2=current.tolist(), residual_J_m2=float(.25-current.sum()),
                pressure_mean_Pa=float(final.mean()), pressure_peak_Pa=float(final.max()),
                sampled_closed_fraction=float(np.mean(final > 0)), worst_iterations=worst)


if __name__ == "__main__":
    for d, m, t, n in ((8, 4, 64, 128), (8, 8, 64, 128), (8, 8, 64, 512),
                       (8, 8, 128, 512), (16, 8, 128, 512), (32, 8, 256, 512)):
        print(json.dumps(compare(d, m, t, samples=n), allow_nan=False))
