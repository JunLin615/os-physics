"""Independent continuous-time comparison on the same P1 plate."""
import json

import numpy as np
from scipy.integrate import solve_ivp

from os_physics.overlap import _clip, _shape
from .platen_feedback import _plate
from .platen_window import sensor, compare
from .platen_cosine import compare as modal


def _operator(x, faces):
    ids = np.array(faces)
    tri = x[ids]
    inv = np.linalg.inv(tri[:, 1:]-tri[:, :1])
    lo, hi = tri.min(axis=1), tri.max(axis=1)
    corners = .001*np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])

    def evaluate(t):
        centre = np.array([.009-.08*abs(t-.1), .0037])
        active = ((hi > centre-.001) & (lo < centre+.001)).all(axis=1)
        matrix = np.zeros((len(x)+1, len(x)+1))
        for i in np.flatnonzero(active):
            index = np.r_[0, ids[i]+1]
            for area, vertices in _clip(centre+corners, tri[i]):
                # Independent edge-midpoint rule, exact for the P1 products.
                mid = (vertices+vertices[[1, 2, 0]])/2
                jump = np.column_stack((np.ones(3), -_shape(tri[i], inv[i], mid)))
                matrix[np.ix_(index, index)] += area/12e-6*(jump.T @ jump)
        if abs(matrix[0, 0]-1.) > 1e-11:
            raise ArithmeticError("footprint not covered")
        return matrix

    return evaluate


def adaptive(n, rtol=1e-7):
    x, faces, cap, H = _plate(n)
    window = sensor(x, faces)
    operator = _operator(x, faces)

    def rhs(t, state):
        T = state[:-2]
        normal = 10.+2*T[0]
        M = operator(t)
        power = .008*normal*np.abs(M[0])
        rates = (power-H @ T-.001*normal*(M @ T))/cap
        return np.r_[rates, window @ T[1:], .016*normal]

    state = np.zeros(len(cap)+2)
    averages = []
    calls = 0
    for a, b in ((0., .075), (.075, .1), (.1, .125)):
        solution = solve_ivp(rhs, (a, b), state, method="DOP853", rtol=rtol,
                             atol=rtol*1e-5, max_step=.01/n)
        if not solution.success:
            raise ArithmeticError(solution.message)
        calls += solution.nfev
        old, state = state, solution.y[:, -1]
        averages.append(float((state[-2]-old[-2])/(b-a)))
    return dict(outward_K=averages[1], return_K=averages[2], calls=calls,
                rtol=rtol, defect_J=float(state[-1]-cap @ state[:-2]))


def split(n=8, steps=16, modes=32, rtol=1e-7):
    fixed = compare(n, steps, return_stroke=True)
    ref = modal(modes)
    if "unresolved" in fixed or "unresolved" in ref:
        return dict(unresolved=True, fixed=fixed, modal=ref)
    timed = adaptive(n, rtol)
    data = dict(fixed=fixed, adaptive=timed, modes=modes)
    for i, key in enumerate(("outward_K", "return_K"), 1):
        limit = ref["history"][i]["mean_K"]
        data[key] = dict(modal=limit, step=fixed[key]-timed[key], spatial=timed[key]-limit)
    return data


if __name__ == "__main__":
    for k in (4, 8):
        print(json.dumps(split(k), allow_nan=False), flush=True)
