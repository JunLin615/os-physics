"""Choose a cold-start direct bead excitation before revealing its Q2 reading."""
import argparse
from itertools import combinations
import json

from os_physics.panel_partition import solve
from .panel_patch import response
from .panel_scenarios import case
from .panel_transform import invert
from .panel_volume import model, step


def direct(build, seconds, watts):
    # The unshielded background cancels, leaving 100 mW into the bead.
    off, on = [build(a, 1-a) for a in (0., 1.)]
    return watts/.1*(on(seconds)-off(seconds))


def predicted(fit, rise, relative, allowance):
    lo, hi = fit["bias_K"]
    error = relative*abs(rise)+allowance
    return [rise+lo-error, rise+hi+error]


def margin(a, b):
    return max(a[0]-b[1], b[0]-a[1])


def design(seconds, watts=.1, relative=.01, allowance=.00025, *, nz=16, ny=32, volume=(16, 40, 16),
           require_pair=True, wire_J_K=None, lag_s=0.):
    if not (seconds and all(0 < t < float("inf") for t in seconds)
            and 0 < watts < float("inf") and 0 <= relative <= 1
            and 0 <= allowance < float("inf")):
        raise ValueError("check times, watts, relative tolerance and thermometer allowance")
    contrasts = [-.5, 0., .5]
    data = case([nz], [10000.], ny, list(volume), contrasts, .5,
                wire_J_K=wire_J_K, lag_s=lag_s)
    data["observations_K"].update(data.pop("holdouts_K"))
    fits = solve(**data)["models"]
    rows = []
    for t in seconds:
        intervals, rises = {}, {}
        for (name, fit), c in zip(fits.items(), contrasts, strict=True):
            if not fit["feasible"]:
                continue
            def build(a, b):
                f = response(ny, nz, (0., .5), to_bead=a, rejected=b, depth_contrast=c,
                             wire_J_K=wire_J_K, lag_s=lag_s)
                return lambda time: invert(f, time)
            rises[name] = direct(build, t, watts)
            intervals[name] = predicted(fit, rises[name], relative, allowance)
        pairs = [margin(a, b) for a, b in combinations(intervals.values(), 2)]
        if require_pair and not pairs:
            raise ValueError("need at least two compatible models")
        rows.append(dict(time_s=t, rise_K=rises, indicated_K=intervals, worst_gap_K=min(pairs, default=None)))
    return data, rows


def study(seconds, watts=.1, relative=.01, allowance=.00025, *, nz=16):
    data, rows = design(seconds, watts, relative, allowance, nz=nz)
    best = max(rows, key=lambda row: row["worst_gap_K"])
    def build(a, b):
        f = model(16, 40, 16, bead=a, rejected=b, depth_contrast=.5)
        return lambda time: step(f, time)
    reading = direct(build, best["time_s"], watts)
    results = {}
    for name, table in data["models_K"].items():
        rise = best["rise_K"].get(name)
        if rise is None:
            results[name] = dict(feasible=False, excluded_before_excitation=True)
            continue
        # One uncertain scalar power and one reading. Relative power error
        # adds a symmetric interval independent of the split and offset.
        error = allowance+relative*abs(rise)
        results[name] = solve(source=data["source"], shared_bias_K=data["shared_bias_K"],
                              responses_K=dict(table, direct=[rise]*3),
                              observations_K=dict(data["observations_K"],
                                                  direct=[reading-error, reading+error]))
    return dict(watts=watts, relative=relative, allowance_K=allowance, nz=nz,
                candidates=rows, selected_s=best["time_s"], reference_K=reading, checked=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times", type=float, nargs="+", default=[.001, .005, .02, .05, .1, .2])
    parser.add_argument("--relative", type=float, default=.01)
    parser.add_argument("--watts", type=float, default=.1)
    parser.add_argument("--nz", type=int, default=16)
    args = parser.parse_args()
    print(json.dumps(study(args.times, args.watts, args.relative, nz=args.nz), allow_nan=False))
