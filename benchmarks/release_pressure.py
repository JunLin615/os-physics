"""Galerkin coupling of lateral modes by pressure-dependent thermal conductance."""
import json
import math

import numpy as np
from scipy.linalg import solve

from .release_modes import _system
from .release_work import pulse


def _operators(a, b, duration, speed, divisions, modes, dt):
    # For midpoint temperatures eliminate all depth nodes except the
    # interface jump. Each mode has only one unknown exchange flux.
    propagators, lifts = [], []
    for m in range(-modes, modes+1):
        q = m*math.tau/.001
        K, M, front, fractions = _system(a, b, duration, abs(q), 0., divisions, separated=True)
        operator = K.astype(complex)
        operator[front[1]:] += 1j*q*speed*M[front[1]:]
        matrix = 2*M/dt+operator
        rhs = np.column_stack((2*M/dt, np.eye(len(M))[:, front]))
        solution = solve(matrix, rhs)
        propagators.append(solution[:, :-2])
        lifts.append(solution[:, -2:])
    P, L = np.array(propagators), np.array(lifts)
    exchange = L[:, :, 0]-L[:, :, 1]
    compliance = exchange[:, 0]-exchange[:, front[1]]
    return P, exchange, compliance, M, front, L @ fractions, fractions


def _release(divisions=8, modes=4, steps=64, background=5000., slope=20000.):
    """Release interval of release_work. Slope includes the pressure scale in W/(m² K)."""
    if (type(modes) is not int or modes < 2 or type(steps) is not int or steps < 1
            or not all(0 <= x < math.inf for x in (background, slope))):
        raise ValueError("need at least two modes, positive steps and nonnegative conductances")
    a = (9., 1e6, .0001, 3e-5, "insulated")
    b = (1., 1e6, .0001, 1e-5, "insulated")
    duration, travel = .001, .5e-6
    dt = duration/steps
    loss = pulse(5e5, 1e12, travel)["loss_J_m2"]
    n = 2*modes+1
    initial = np.zeros(n)
    initial[modes] = loss[0]
    for i in (1, 2):
        initial[modes+i] = initial[modes-i] = loss[i]/2
    initial *= 2*.8/duration

    P, exchange, compliance, M, front, lift, fractions = _operators(
        a, b, duration, travel/duration, divisions, modes, dt)
    source = lift*initial[:, None]
    adjacent = .5*(np.eye(n, k=1)+np.eye(n, k=-1))
    state = np.zeros_like(source)
    max_defect = np.zeros(2)
    omitted = 0.
    previous = np.zeros(2)
    for j in range(steps):
        remaining = 1-(j+.5)/steps
        H = background*np.eye(n)+slope*remaining*(np.eye(n)+adjacent)
        free = np.einsum("ijk,ik->ij", P, state)+source*remaining
        jump = solve(np.eye(n)+compliance[:, None]*H, free[:, 0]-free[:, front[1]])
        flux = H @ jump
        midpoint = free-exchange*flux[:, None]
        # Multiplication by the cosine generates just one extra mode pair
        # from the retained field. Record the cosine+sine amplitude.
        omitted = max(omitted, float(slope*remaining*abs(jump[-1])))
        state = 2*midpoint-state

        mass = M @ state[modes]
        storage = np.array([mass[:front[1]].sum(), mass[front[1]:].sum()]).real
        rates = fractions*(remaining*initial[modes])+np.array([-1., 1.])*flux[modes].real
        max_defect = np.maximum(max_defect, abs(storage-previous-dt*rates))
        previous = storage
    surfaces = state[:, front]
    return state, a, b, dict(divisions=divisions, modes=modes, steps=steps, background=background, slope=slope,
                storage_J_m2=storage.tolist(), residual_J_m2=float(.8*loss[0]-storage.sum()),
                origin_K=surfaces.sum(axis=0).real.tolist(),
                max_step_defect_J_m2=max_defect.tolist(), omitted_peak_W_m2=omitted,
                highest_K=(2*abs(surfaces[-1])).tolist())


def compare(divisions=8, modes=4, steps=64, background=5000., slope=20000.):
    """Release interval of release_work. Conductances in W/(m² K)."""
    return _release(divisions, modes, steps, background, slope)[-1]


if __name__ == "__main__":
    for n, m, t in ((8, 2, 64), (8, 4, 64), (8, 8, 64), (8, 8, 128),
                    (16, 8, 128), (32, 8, 128), (32, 8, 256)):
        print(json.dumps(compare(n, m, t), allow_nan=False))
