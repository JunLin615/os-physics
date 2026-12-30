"""Plan a cold-start heater check after refitting the same long and short records."""
import argparse
from itertools import combinations
import json

from os_physics.panel_jump import solve
from .panel_excitation import direct
from .panel_mismatch import compare, reference
from .panel_patch import response
from .panel_transform import invert
from .panel_volume import model, step


def direct_rise(fit, t):
    """Nominal cold-start step response at t for one calibrated sensor."""
    if "q2" in fit:
        transform = model(*fit["q2"], direct_W=.1, cells=fit["cells"],
                          depth_contrast=fit["depth_contrast"],
                          wire_J_K=fit["wire_J_K"], lag_s=fit["lag_s"])
        return step(transform, t)
    def build(a, b):
        transform = response(fit["ny"], fit["nz"], (0., .5), to_bead=a, rejected=b,
                             depth_contrast=fit["depth_contrast"],
                             wire_J_K=fit["wire_J_K"], lag_s=fit["lag_s"])
        return lambda t: invert(transform, t)
    return direct(build, t, .1)


def inputs(fits, times, jumps, relative=.05, allowance=.00025):
    if len(set(times)) < 3 or any(not 0 < t < float("inf") for t in times):
        raise ValueError("use at least three distinct positive reading times")
    if not jumps or any(not 0 <= j < float("inf") for j in jumps):
        raise ValueError("use finite nonnegative candidate jump times")
    models, excluded, unresolved = {}, [], []
    for i, fit in enumerate(fits):
        name = f"model_{i}"
        if "unresolved" in fit:
            unresolved.append(dict(model=name, reason=fit["unresolved"]))
            continue
        if not fit["joint"]["feasible"]:
            excluded.append(name)
            continue

        durations = {t-j for t in times for j in [0., *jumps] if t > j}
        try:
            steps = {t: direct_rise(fit, t) for t in sorted(durations)}
        except ArithmeticError as exc:
            unresolved.append(dict(model=name, reason=str(exc)))
            continue
        models[name] = dict(bias_K=fit["joint"]["bias_K"],
                            step_K=[steps[t] for t in times],
                            delayed_K=[[steps.get(t-j, 0.) for t in times] for j in jumps])
    return dict(source="synthetic 100 mW direct bead excitation after common calibration",
                times_s=times, jump_s=jumps, shared_time=False, relative=relative,
                allowance_K=allowance, models=models), excluded, unresolved


def subset(data, indices):
    models = {}
    for k, row in data["models"].items():
        models[k] = dict(bias_K=row["bias_K"], step_K=[row["step_K"][i] for i in indices],
                         delayed_K=[[v[i] for i in indices] for v in row["delayed_K"]])
    return dict(data, models=models, times_s=[data["times_s"][i] for i in indices])


def plan(data):
    """Keep the limiting pair and both actual jump times at every tested schedule."""
    if len(data["models"]) < 2:
        return []
    rows = []
    for indices in combinations(range(len(data["times_s"])), 3):
        case = subset(data, indices)
        result = solve(**case)
        limits = [p for p in result["checks"] if p["first_overlap"] == result["first_overlap"]]
        rows.append(dict(indices=indices, times_s=case["times_s"],
                         first_overlap=result["first_overlap"],
                         limiting=limits if result["first_overlap"] is not None else []))
    return rows


def study(times, jumps, nz, cells):
    observations = reference(16, 40, 16, depth_contrast=.5, wire_J_K=.002, lag_s=.003, cells=cells)
    fits = list(compare(observations, nz=nz, lags=[0., .0029, .003, .0031]))
    data, excluded, unresolved = inputs(fits, sorted(set(times)), jumps)
    rows = plan(data)
    return dict(cells=cells, observations_K=observations, fits=fits, excluded=excluded,
                unresolved=unresolved, design=data, schedules=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times", nargs="+", type=float, default=[.001, .005, .02, .1])
    parser.add_argument("--jumps", nargs="+", type=float, default=[.004, .005, .02])
    parser.add_argument("--nz", type=int, default=16)
    parser.add_argument("--cells", type=int, default=256)
    print(json.dumps(study(**vars(parser.parse_args())), allow_nan=False))
