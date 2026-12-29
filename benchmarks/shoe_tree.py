"""Exhaust pressure guesses at every substep of two synthetic P1 coupons."""
from itertools import combinations
import json
import math

import numpy as np

from os_physics import solve
from .shoe_branches import model as uniform, roots
from .shoe_reseed import FAILURES, compare
from .shoe_restart import coupon
from .shoe_window import request


def _advance(model, initial, dt, bath, seed):
    # Both coupons have one x-normal elastic stop and no other drive.
    spec = dict(model["stop_feedback"], bath_K=bath, initial_Pa=seed)
    fields = solve(dict(model, initial_K=initial, times_s=[0., dt],
                        snapshot_indices=[0], stop_feedback=spec))
    row = fields["intervals"][0]["stop_feedback"]
    surface = fields["stop_surface"]
    if surface["nodes"] != row["nodes"]:
        raise ValueError("unexpected stop node ordering")
    stop = model["structure"]["stops"][0]
    u = np.asarray(fields["snapshots"][0]["structure"]["displacement_m"])
    p = stop["stiffness_N_m3"]*(u[row["nodes"], 0]-stop["gap_m"])
    return dict(temperature_K=fields["temperature_K"], start_Pa=p.tolist(),
                end_Pa=row["signed_pressure_Pa"], compression_N=row["compression_N"],
                iterations=len(row["trace_Pa"]), heat_J=row["heat_J"],
                active_area_m2=row["active_area_m2"]), surface


def explore(steps=2, seeds=(0., 5e7), warm_only=False, shape=(2, 2, 1),
            gap_um=5.04, dense=8, max_trials=64):
    """Use equal subdivisions per half second. Never coalesce near-equal states."""
    if any(type(n) is not int or n < 1 for n in (steps, dense, max_trials)):
        raise ValueError("positive integer counts required")
    if (len(seeds) < 2 or any(type(s) not in (int, float) or not 0 <= s < math.inf
                              for s in seeds) or len(set(seeds)) != len(seeds)):
        raise ValueError("use distinct finite nonnegative pressure seeds")
    width, cost = 1, 0
    for _ in range(2*steps):
        width *= len(seeds)
        cost += width
        if cost > max_trials:
            raise ValueError("tree exceeds max_trials, reduce steps or seeds")

    trials, pairs, leaves = [], [], []
    result = dict(steps_per_half=steps, seeds_Pa=seeds, possible_paths=width,
                  trials=trials, siblings=pairs, leaves=leaves)
    ref = None
    if warm_only:
        model = uniform(1, 0.)
        result.update(case="uniform", first_step_roots_K=[300+t for t, _ in roots(.5/steps)])
    else:
        model, _ = coupon(*shape, gap_m=gap_um*1e-6)
        result.update(case="reversal", mesh=shape, gap_um=gap_um, reference_steps_per_bath=dense)
        try:
            ref = request(shape, dense, (.25, .75), gap_um)
        except FAILURES as exc:
            result["reference_unresolved"] = str(exc)

    times = np.linspace(0., 1., 2*steps+1).tolist()
    frontier = [()]
    for k, (a, b) in enumerate(zip(times, times[1:])):
        bath = 320. if warm_only or k >= steps else 290.
        children = []
        for path in frontier:
            parent = path[-1] if path else None
            initial = trials[parent]["temperature_K"] if path else model["initial_K"]
            solved = []
            for seed in seeds:
                i = len(trials)
                trial = dict(parent=parent, span_s=[a, b], bath_K=bath, seed_Pa=seed)
                trials.append(trial)
                try:
                    state, surface = _advance(model, initial, b-a, bath, seed)
                except FAILURES as exc:
                    trial["unresolved"] = str(exc)
                    continue
                trial.update(state)
                solved.append(i)
                children.append(path+(i,))
                if b == 1.:
                    rows = [trials[j] for j in children[-1]]
                    leaf = dict(path=children[-1], heat_J=math.fsum(r["heat_J"] for r in rows))
                    leaves.append(leaf)
                    if ref is not None:
                        history = dict(frame="coupon",
                            a=dict(nodes_m=surface["points_m"], triangles=surface["faces"]),
                            area_history=dict(times_s=times, window_s=[.25, .75],
                                signed_pressure_Pa=[rows[0]["start_Pa"]]+[r["end_Pa"] for r in rows]))
                        try:
                            leaf["to_reference"] = compare(history, ref)
                        except FAILURES as exc:
                            leaf["to_reference"] = dict(unresolved=str(exc))
            for i, j in combinations(solved, 2):
                x, y = trials[i], trials[j]
                pairs.append(dict(trials=[i, j],
                    peak_K=float(np.max(np.abs(np.subtract(x["temperature_K"], y["temperature_K"])))),
                    peak_Pa=float(np.max(np.abs(np.subtract(x["end_Pa"], y["end_Pa"])))),
                    delta_N=y["compression_N"]-x["compression_N"],
                    delta_J=y["heat_J"]-x["heat_J"]))
        frontier = children
    return result


if __name__ == "__main__":
    for options in (dict(warm_only=True, steps=1), dict(warm_only=True), dict()):
        try:
            print(json.dumps(explore(**options), allow_nan=False), flush=True)
        except FAILURES as exc:
            print(json.dumps(dict(options=options, unresolved=str(exc))))
