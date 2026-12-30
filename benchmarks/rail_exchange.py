"""Separate pressure-integration and solid time-step effects on moving rail heat."""
import argparse
import json

import numpy as np

from os_physics import solve
from .rail_temperature import case


def model(n=1, rule="affine"):
    if type(n) is not int or n < 1:
        raise ValueError("expected positive steps per stroke")
    data = case(32)
    data["slip_rule"] = "linear"
    data["rail"]["heat_rule"] = rule
    data["patches"][0].update(bath_K=298., background_W_m2K=100.)
    points = np.array([[0., 0., 0.], [0., 3.e-6, 0.], [2.e-6, .010003, 0.], [0., .002003, 0.]])
    data["steps"] = [dict(support_m=[p.tolist()]) for a, b in zip(points, points[1:])
                     for p in np.linspace(a, b, n+1)[1:]]
    data["thermal"]["times_s"] = np.linspace(0., 3., 3*n+1).tolist()
    return data


def reference(method="DOP853", tolerance=1.e-11):
    """Continuous time on this specific synthetic cube and prescribed strokes."""
    from itertools import permutations
    from scipy.integrate import solve_ivp

    # Six equal tetrahedra in a 1 cm cube. Along each coordinate path
    # the three successive nodal differences are the gradient times side.
    mass = np.zeros(8)
    H = np.zeros((8, 8))
    for axes in permutations([1, 2, 4]):
        ids = np.cumsum([0, *axes])
        mass[ids] += 1/24
        difference = np.diff(np.eye(8)[ids], axis=0)
        H += .1/6*(difference.T @ difference)
    # Vertex fractions of the two right-face triangles split on edge 1-7.
    weights = np.array([0., 2., 0., 1., 0., 1., 0., 2.])/6
    # [temperature shifts, bath joules, fixed-node joules, friction joules]
    state = np.zeros(11)
    # Each segment has constant slip speed and affine normal force.
    for duration, first, last, speed in [(1., 10., 10., 0.), (.5, 10., 0., .010006),
                                         (1., 0., 0., 0.), (.5, 0., 10., .007994)]:
        def rate(t, y):
            load = first+(last-first)*t/duration
            friction = .3*load*speed
            flow = weights*(.01+.01*load)*(y[:8]+2.)
            net = .25*friction*weights-H @ y[:8]-flow
            return np.r_[0., net[1:]/mass[1:], flow.sum(), net[0], friction]

        result = solve_ivp(rate, (0., duration), state, method=method, rtol=tolerance,
                           atol=tolerance*.01)
        if not result.success:
            return dict(method=method, unresolved=result.message)
        state = result.y[:, -1]
    bath, fixed, work = state[8:]
    return dict(method=method, exchanged_J=bath, min_final_K=300.+min(state[:8]),
                rail_stored_J=.75*work, imbalance_J=.25*work-bath-fixed-mass @ state[:8])


def compare(n, rule):
    data = model(n, rule)
    try:
        history = solve(data)["history"]
    except RuntimeError as exc:
        return dict(n=n, rule=rule, unresolved=str(exc))
    return dict(n=n, rule=rule, exchanged_J=sum(sum(r["heat_out_W"]) for r in history)/n,
                min_final_K=min(history[-1]["temperature_K"]),
                max_imbalance_J=max(abs(r["imbalance_J"]) for r in history),
                rail_stored_J=history[-1]["rail"]["stored_J"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--steps", nargs="+", type=int, default=[1, 2, 4, 8, 16])
    parser.add_argument("--reference", action="store_true")
    args = parser.parse_args()
    if args.reference:
        for method in ("DOP853", "Radau"):
            print(json.dumps(reference(method), allow_nan=False), flush=True)
    for n in args.steps:
        for rule in ("endpoint", "affine"):
            print(json.dumps(compare(n, rule), allow_nan=False), flush=True)
