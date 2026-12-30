"""Separate time stepping and spatial error on a fixed synthetic detector."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve


def case(steps=1, integrator="backward_euler", scale=1, lag_s=None):
    path = Path(__file__).resolve().parents[1]/"examples/cube_probe.json"
    data = json.loads(path.read_text())
    grid = data["grid"]
    q = np.asarray(grid.pop("generation_W_m3")).reshape(2, 4, 4)
    q = q.repeat(scale, 0).repeat(scale, 1).repeat(scale, 2)
    dx = 20e-9/scale
    grid.update(capacity_J_m3K=1e6, shape=list(q.shape[::-1]), spacing_m=[dx]*3)
    power = (q.ravel()*dx**3).tolist()
    data.update(times_s=np.linspace(0., 2e-9, 2*steps+1).tolist(),
                extra_power_W=[power]*steps+[[0.]*q.size]*steps,
                initial_K=[300.]*q.size, integrator=integrator)
    if lag_s is not None:
        data["grid_probes"]["sensor"]["lag_s"] = lag_s
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--steps", type=int, default=1)
    p.add_argument("--scale", type=int, default=1)
    p.add_argument("--exact-grid", action="store_true")
    p.add_argument("--lag-s", type=float)
    p.add_argument("--initial-indicated-k", type=float)
    p.add_argument("--window-s", type=float, nargs=2, action="append")
    p.add_argument("--grid-modal", action="store_true")
    p.add_argument("--sampling-audit", action="store_true")
    args = p.parse_args()
    data = case(args.steps, "exponential" if args.exact_grid else "backward_euler",
                args.scale, args.lag_s)
    if args.sampling_audit:
        if not args.window_s:
            p.error("--sampling-audit requires --window-s")
        data["grid_probes"]["sensor"]["sampling_audit"] = True
    if args.grid_modal or args.sampling_audit:
        data["grid_probes"]["sensor"]["grid_modal"] = True
    if args.initial_indicated_k is not None:
        if args.lag_s is None:
            p.error("--initial-indicated-k requires --lag-s")
        data["grid_probes"]["sensor"]["initial_indicated_K"] = args.initial_indicated_k
    if args.window_s:
        if args.lag_s is None:
            p.error("--window-s requires --lag-s")
        data["grid_probes"]["sensor"]["windows_s"] = args.window_s
    print(json.dumps(data, allow_nan=False))
