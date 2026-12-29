"""Place paired meter checks to limit undetected synthetic export changes."""
import argparse
from itertools import combinations, product
import json
from math import isfinite

import numpy as np

from .tank_law import experiment
from .tank_scale import observations


def patterns(active, runs):
    """Separated excursions in heater-on order, each with its own efficiency drop."""
    if type(runs) is not int or runs not in (1, 2):
        raise ValueError("select one or two excursions")
    for edges in combinations(range(len(active)+1), 2*runs):
        groups = [active[a:b] for a, b in zip(edges[::2], edges[1::2])]
        for drops in product((.10, 0.), repeat=runs):
            yield groups, drops


def scenarios(runs=1, *, indices=None):
    request, baseline = experiment()
    data = request["study"]
    run = data["holdout"]
    heater = np.asarray(run["heater_W"])
    rates = np.asarray(data["rates_kg_s"])*1.02*1.04**np.asarray(data["drift_shape"])
    active = np.flatnonzero(heater).tolist()
    x = (np.arange(len(heater))-7.5)/8
    eta = .88-.04*x*x
    share = .12-.02*x+.03*x*x
    records = []
    choices = list(patterns(active, runs))
    if indices is not None:
        selected = list(indices)
        if (not selected or any(type(i) is not int or not 0 <= i < len(choices)
                                for i in selected) or len(set(selected)) != len(selected)):
            raise ValueError(f"choose distinct scenario indices from 0 to {len(choices)-1}")
        choices = [choices[i] for i in selected]
    for groups, drops in choices:
        powered = sum(groups, [])
        mask = np.zeros_like(heater)
        mask[powered] = 1.
        decrement = np.zeros_like(heater)
        for group, drop in zip(groups, drops):
            decrement[group] = drop
        total = heater*(eta-decrement)
        wall = total*(share+.05*mask)
        changed = observations(rates, run["bath_K"], total-wall, wall)
        # Compare whole-run energy changes. Initial states and inlets cancel.
        fluid, wall_K, _, export, loss = changed[-1]-baseline[-1]
        stored = .008*1.03*fluid*(1000+5*(changed[-1, 0]+baseline[-1, 0]-600))
        stored += 6*wall_K
        supplied = -np.dot(heater*decrement, np.diff(data["times_s"]))
        records.append(dict(
            balance_error_J=float(stored+export+loss-supplied),
            intervals=powered, wall_fraction_rise=.05,
            **(dict(efficiency_drop=drops[0]) if runs == 1 else
               dict(excursions=[dict(intervals=g, efficiency_drop=d)
                                for g, d in zip(groups, drops)])),
            total_delta_W=(1.04*(total-heater*eta)).tolist(),
            wall_delta_W=(.94*(wall-heater*eta*share)).tolist(),
            export_delta_J=float(export)))
    return sorted({row[1] for row in request["checks"]}), active, records


def compare(existing, active, records, budget=1, tolerance_W=.06, total_only=False):
    candidates = sorted(set(active)-set(existing))
    if type(budget) is not int or not 0 <= budget <= len(candidates):
        raise ValueError(f"budget must be an integer from 0 to {len(candidates)}")
    if not isfinite(tolerance_W) or tolerance_W < 0:
        raise ValueError("require finite nonnegative tolerance_W")
    keys = ["total_delta_W"] if total_only else ["total_delta_W", "wall_delta_W"]
    rows = []
    for added in combinations(candidates, budget):
        checked = set(existing).union(added)
        missed = [i for i, r in enumerate(records)
                  if all(abs(r[key][k]) <= tolerance_W for k in checked for key in keys)]
        worst = max((abs(records[i]["export_delta_J"]) for i in missed), default=0.)
        rows.append(dict(added=list(added), missed=missed, worst_abs_J=worst))
    return sorted(rows, key=lambda row: (row["worst_abs_J"], len(row["missed"]), row["added"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--budget", type=int, default=1)
    parser.add_argument("--tolerance-W", type=float, default=.06)
    parser.add_argument("--total-only", action="store_true")
    args = parser.parse_args()
    existing, active, records = scenarios()
    try:
        designs = compare(existing, active, records, **vars(args))
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(dict(existing=existing, active=active, records=records,
                          settings=vars(args), designs=designs), allow_nan=False))
