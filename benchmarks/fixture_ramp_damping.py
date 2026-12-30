"""Switch Rayleigh damping terms independently on a shared thermal ramp with live stops."""
import argparse
import json

import numpy as np

from .fixture_dynamic import advance, exposure, rest
from .fixture_initial_paths import split
from .fixture_initial_ramp import prepare, temperatures
from .fixture_pressure import bracket
from .fixture_pressure_replay import replay


def force_effect(bounds, signs):
    """Signed combination of separate force intervals on the stored traces."""
    lo = hi = 0.
    for row, sign in zip(bounds, signs, strict=True):
        a, b = row["lower_N"], row["upper_N"]
        lo += min(sign*a, sign*b)
        hi += max(sign*a, sign*b)
    return dict(lower_N=lo, upper_N=hi)


def report(traces, bounds, gate):
    """Zero, mass, bulk stiffness and both. Interactions use both minus singles plus zero."""
    pieces = split(*traces)
    parts = dict(mass=pieces["motion"], bulk=pieces["thermal"],
                 interaction=pieces["interaction"], total=pieces["total"])
    signs = dict(mass=(-1, 1, 0, 0), bulk=(-1, 0, 1, 0), interaction=(1, -1, -1, 1),
                 total=(-1, 0, 0, 1))
    return {key: dict(window=exposure(path, *gate),
                      final_nrad=path[-1]["tilt_nrad"],
                      force_N=[force_effect(row, signs[key]) for row in bounds])
            for key, path in parts.items()}


def check(steps=8, rise_K=.01, alpha=635.18, beta=1.02558e-6, depth=6):
    if (type(steps) is not int or steps < 1 or type(depth) is not int or depth < 0
            or not np.isfinite(rise_K) or not 0 <= alpha < np.inf or not 0 <= beta < np.inf):
        raise ValueError("positive steps, nonnegative depth and damping, finite rise required")
    run = prepare()
    if "unresolved" in run:
        return run
    gate, dt = (5.e-7, 1.5e-6), 6.e-6/steps
    run = dict(run, tolerance_N=1.e-11, dynamic_tolerance_N=1.e-14)
    cases = [(0., 0.), (alpha, 0.), (0., beta), (alpha, beta)]
    motions = [[] for _ in cases]
    bounds, initial, previous = [], [], []
    traces = [[] for _ in cases]
    out = dict(steps=steps, rise_K=rise_K, alpha_per_s=alpha, beta_s=beta, depth=depth, gate_s=gate)

    def observe(state, frame, u):
        if frame is None:
            initial.append(state)
            for path in motions[:-1]:
                current = rest(state)
                previous.append(current)
                path.append(current[:3])
        else:
            for i, (a, b) in enumerate(cases[:-1]):
                current, _, _ = advance(state, previous[i], frame, 2700., dt,
                                        alpha_per_s=a, beta_s=b)
                previous[i] = current
                motions[i].append(current[:3])

    try:
        replay(run, temperatures(run, rise_K, steps), dt, 2700., alpha, beta,
               observe=observe, motion=motions[-1])
    except ArithmeticError as exc:
        return dict(out, unresolved=str(exc))
    state, = initial
    trace, shape, gap, _ = state["cut_law"]
    probe = np.zeros_like(state["initial"])
    probe[state["probe_dofs"]] = [1.e9/.008, -1.e9/.008]
    probe = probe[state["free"]]
    origin = motions[0][0][0]
    for i, row in enumerate(zip(*motions, strict=True)):
        values = []
        for path, (u, v, _) in zip(traces, row, strict=True):
            path.append(dict(time_s=i*dt, tilt_nrad=probe @ (u-origin), tilt_rate_nrad_s=probe @ v))
            values.append(bracket((trace @ u-gap).reshape(shape)*1.e9, depth))
        if i:
            bounds.append(values)
        else:
            out["initial_force_N"] = values[0]
    return dict(out, effects=report(traces, bounds, gate),
                paths=[dict(alpha_per_s=a, beta_s=b, tilt_change=path,
                            force_N=[row[i] for row in bounds])
                       for i, ((a, b), path) in enumerate(zip(cases, traces, strict=True))])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, default=8)
    p.add_argument("--rise-K", type=float, default=.01)
    p.add_argument("--alpha", type=float, default=635.18)
    p.add_argument("--beta", type=float, default=1.02558e-6)
    p.add_argument("--depth", type=int, default=6)
    print(json.dumps(check(**vars(p.parse_args())), allow_nan=False))
