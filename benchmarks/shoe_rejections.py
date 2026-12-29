"""Audit selected, discarded and missed roots for the synthetic uniform warm shoe."""
import json

from numpy.polynomial import Polynomial

from os_physics.stop_starts import compare
from .shoe_branches import model


def branches(start_K, dt):
    """Independent scalar balance for a heating step in the 300–320 K band."""
    if not 300 <= start_K <= 320 or not dt > 0:
        raise ValueError("use a positive heating interval and 300–320 K start")
    x, y = Polynomial([0., 1.]), start_K-300.
    slope = .4e-6/(1/5e8 + 1/3.5e8)
    before = slope*max(y-5., 0.)
    force = slope*(x-5.)
    heat = .01*dt*force*(x-20.)
    stress_heat = .4e-6*(force-before)*(300.+(x+y)/2)
    balance = 2*(x-y)+heat-stress_heat
    rows = []
    if y <= 5:
        rows.append(dict(temperature_K=start_K, compression_N=0., heat_J=0.))
    for z in balance.roots():
        if z.imag == 0 and 5 < z.real <= 20:
            rise = float(z.real)
            rows.append(dict(temperature_K=300.+rise, compression_N=float(force(rise)),
                             heat_J=float(heat(rise))))
    return rows


def continue_paths(root, end, later):
    """Restart each root, following the chosen time partition after the attempt."""
    paths = [dict(temperature_K=[root["temperature_K"]], heat_J=root["heat_J"])]
    for t in later:
        paths = [dict(temperature_K=path["temperature_K"]+[row["temperature_K"]],
                      heat_J=path["heat_J"]+row["heat_J"])
                 for path in paths for row in branches(path["temperature_K"][-1], t-end)]
        end = t
    return paths


def audit(seeds=(15e6, 0.), spread_K=1e-6, spread_N=1e-4, depth=1, iterations=100):
    """Two half-second base steps. Continue alternatives only for a complete partition."""
    if depth not in (0, 1):
        raise ValueError("this two-step benchmark uses zero or one retry level")
    case = model(2, 0.)
    case["stop_feedback"]["max_iterations"] = iterations
    restart = dict(depth=depth, spread_K=spread_K, spread_N=spread_N)
    run = compare(case, list(seeds), restart=restart)
    endpoints = [run["attempts"][i]["span_s"][1] for i in run["accepted"]]
    report = dict(seeds_Pa=seeds, restart=restart, max_iterations=iterations, run=run)
    if run["complete"]:
        final = run["temperature_K"][0]
        report.update(final_K=final, selected_heat_J=run["heat_J"])
    start, prefix = 300., 0.
    for attempt in run["attempts"]:
        left, right = attempt["span_s"]
        roots = branches(start, right-left)
        attempt.update(start_K=start, prefix_heat_J=prefix, roots=roots)
        for root in roots:
            root["nearest_for_trials"] = []
            if run["complete"]:
                later = [t for t in endpoints if t > right]
                paths = continue_paths(root, right, later)
                root.update(times_s=[right]+later, paths=paths)
                for path in paths:
                    path.update(final_change_K=path["temperature_K"][-1]-final,
                                total_change_J=prefix+path["heat_J"]-run["heat_J"])
        for j, trial in enumerate(attempt["trials"]):
            if "unresolved" in trial or not roots:
                continue
            temp = trial["mean_temperature_K"][0]
            index = min(range(len(roots)), key=lambda k: abs(temp-roots[k]["temperature_K"]))
            root = roots[index]
            root["nearest_for_trials"].append(j)
            trial.update(nearest_root=index, difference_K=temp-root["temperature_K"],
                         difference_N=trial["compression_N"][0]-root["compression_N"],
                         difference_J=trial["heat_J"][0]-root["heat_J"])
        if "selected_trial" in attempt:
            chosen = attempt["trials"][attempt["selected_trial"]]
            start = chosen["mean_temperature_K"][0]
            prefix += chosen["heat_J"][0]
    return report


if __name__ == "__main__":
    for options in ({}, dict(spread_K=30., spread_N=1500.),
                    dict(seeds=(0., 15e6), spread_K=30., spread_N=1500.),
                    dict(iterations=2)):
        print(json.dumps(audit(**options), allow_nan=False), flush=True)
