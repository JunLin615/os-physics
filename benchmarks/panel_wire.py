"""Time-step the shielded Q2 panel with a uniform conducting wire to the bath."""
import argparse
import json

import numpy as np
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu

from .panel_bead_tensor import system


def network(nx, ny, cells, wire=.002, sink=1000.):
    """Assemble consistent P1 lead elements. The bead is their first node."""
    if type(cells) is not int or cells < 1 or not 0 < wire < np.inf:
        raise ValueError("give a positive wire cell count and total heat capacity")
    M, K, q = system(nx, ny, 1e4, .01, True, sink=sink)
    bead = len(q)-1
    K[bead, bead] -= .01
    M, K = [np.pad(a, ((0, cells), (0, cells))) for a in (M, K)]
    for i in range(bead, bead+cells):
        sl = slice(i, i+2)
        M[sl, sl] += wire/(6*cells)*np.array([[2., 1.], [1., 2.]])
        K[sl, sl] += .01*cells*np.array([[1., -1.], [-1., 1.]])
    # Retain the bath row to recover the reaction including capacitive coupling.
    return csc_matrix(M), csc_matrix(K), np.pad(q, (0, cells)), bead


def compare(nx, ny, cells, steps, threshold=.45):
    """Backward Euler with separate heating and cooling, steps per 100 ms."""
    if type(steps) is not int or steps < 1 or not 0 < threshold < np.inf:
        raise ValueError("give positive steps and threshold rise")
    M, K, q, bead = network(nx, ny, cells)
    dt = .1/steps
    factor = splu((M+dt*K)[:-1, :-1])
    state = np.zeros_like(q)
    hot, max_residual = 0., 0.
    phases = []
    for load in (q, np.zeros_like(q)):
        start = state
        bath, film = 0., 0.
        for _ in range(steps):
            previous = state
            state = np.append(factor.solve((M @ previous + dt*load)[:-1]), 0.)
            conduction = K @ state
            storage = M @ (state-previous)
            residual = storage + dt*(conduction-load)
            max_residual = max(max_residual, np.linalg.norm(residual[:-1], 1))
            bath -= residual[-1]
            film += dt*conduction.sum()
            a, b = previous[bead]-threshold, state[bead]-threshold
            if min(a, b) > 0:
                hot += dt
            elif max(a, b) > 0:
                hot += dt*max(a, b)/abs(a-b)
        energy = float((M @ (state-start)).sum())
        phases.append(dict(end_K=float(state[bead]), wire_bath_J=float(bath), film_J=float(film),
                           stored_J=energy, imbalance_J=float(energy+bath+film-.1*load.sum())))
    return dict(nx=nx, ny=ny, cells=cells, steps=steps, threshold_rise_K=threshold,
                phases=phases, max_step_residual_J=float(max_residual), linear_hot_s=float(hot))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--nx", type=int, default=8)
    p.add_argument("--ny", type=int, default=20)
    p.add_argument("--cells", type=int, nargs="+", default=[1, 4, 16])
    p.add_argument("--steps", type=int, nargs="+", default=[10, 100, 1000])
    p.add_argument("--threshold", type=float, default=.45)
    a = p.parse_args()
    for cells in a.cells:
        for steps in a.steps:
            print(json.dumps(compare(a.nx, a.ny, cells, steps, a.threshold), allow_nan=False),
                  flush=True)
