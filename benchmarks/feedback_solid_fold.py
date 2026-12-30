"""Locate local power turns in a fixed projected prism from a singular tangent."""
import argparse
import json

import numpy as np
from scipy.optimize import root

from .feedback_solid import absorb
from .feedback_solid_branches import setup, attempts


def turn(system, peak_rise, h=.001):
    _, _, weights, angles, B, active, response, *_ = system
    G = response[active]
    P = B[:, active]
    size = len(active)
    if not 0 < h < 1 or not 0 < peak_rise < 60:
        raise ValueError("choose a positive slope step below 1 K and peak rise below 60 K")

    def source(d):
        return G @ absorb(weights, angles, 300.+P @ d)

    def jacobian(d, watts):
        t = 300.+P @ d
        slope = (absorb(weights, angles, t+h)-absorb(weights, angles, t-h))/(2*h)
        return np.eye(size)-watts*(G*slope) @ P

    def equations(x):
        d, watts, v = x[:size], x[size], x[size+1:]
        return np.r_[d-watts*source(d), jacobian(d, watts) @ v, v @ v-1.]

    # Uniform absorption on the clipped beam approximates the rise profile.
    shape = G @ weights
    start = peak_rise*shape/shape.max()
    power = peak_rise/source(start).max()
    v = np.linalg.svd(jacobian(start, power))[2][-1]
    fit = root(equations, np.r_[start, power, v], tol=1e-9)
    d, watts = fit.x[:size], float(fit.x[size])
    error = float(abs(fit.fun).max())
    if not fit.success or watts <= 0 or error > 1e-7:
        raise RuntimeError(f"unresolved candidate {error}: {fit.message}")
    left, values, right = np.linalg.svd(jacobian(d, watts))
    v, w = right[-1], left[:, -1]
    slope = -w @ source(d)
    curvature = []
    for step in (.01, .005):
        curvature.append(float(-watts*w @ (source(d+step*v)-2*source(d)+source(d-step*v))/step**2))
    return dict(peak_K=float(300+d.max()), incident_W=watts, singular=values.tolist(),
                error=error, power_projection_K_W=float(slope), curvature_per_K=curvature,
                rise_K=d.tolist(), direction=v.tolist())


def nearby(system, fold, offset=.001):
    """Predict the two starts on the side indicated by projected curvature."""
    slope = fold["power_projection_K_W"]
    curvature = fold["curvature_per_K"][-1]
    if not 0 < offset < fold["incident_W"] or not slope*curvature:
        raise ValueError("nonzero projections and small positive power offset required")
    power = fold["incident_W"]-np.sign(slope*curvature)*offset
    length = np.sqrt(abs(2*slope*offset/curvature))
    case, _, _, _, _, active, _, _, _, free = system
    seeds = []
    for sign in (-1, 1):
        seed = np.full(len(case["structure"]["nodes_m"]), 300.)
        seed[free[active]] += fold["rise_K"]+sign*length*np.array(fold["direction"])
        seeds.append(seed.tolist())
    pair = list(attempts(system, float(power), seeds))
    for sign, row in zip((-1, 1), pair):
        row.pop("seed_K")
        row["direction_sign"] = sign
    return pair


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, nargs="+", default=[4, 6])
    p.add_argument("--depth", type=int, nargs="+", default=[2, 4])
    p.add_argument("--order", type=int, default=3)
    p.add_argument("--rise", type=float, nargs="+", default=[10., 14.])
    p.add_argument("--h", type=float, default=.001)
    args = p.parse_args()
    for n in args.n:
        for depth in args.depth:
            system = setup(n, depth, args.order)
            for rise in args.rise:
                row = dict(n=n, depth=depth, order=args.order, initial_rise_K=rise, h_K=args.h)
                try:
                    row.update(turn(system, rise, args.h))
                    row["nearby"] = nearby(system, row)
                except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                    row.update(unresolved=str(exc))
                print(json.dumps(row, allow_nan=False), flush=True)
