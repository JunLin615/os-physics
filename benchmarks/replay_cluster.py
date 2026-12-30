"""Exchange modal projections between installations, retaining physical channel identity."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics import solve
from os_physics.correlate import _compare, _project
from os_physics.project import loads


def snapshot(case):
    model = case["model"]
    result = solve(model)
    modes = np.array(result["mode_shapes"])
    projection, _ = _project(model, case["channels"], modes, case["tolerance_m"],
                              result.get("mid_edges"))
    return dict(case=case, frequency_Hz=result["frequency_Hz"],
                projected=dict(zip(case["channels"], projection.T.tolist())))


def compare(first, second):
    case = first["case"]
    if case != second["case"]:
        raise ValueError("expected identical modal input and sensor definitions")
    channels = case["channels"]
    target = case["target"]
    names = [str(i) for i in target]
    rows = {}
    matrices = []
    for record in (first, second):
        a = np.array([record["projected"][k] for k in channels], float).T
        hz = record["frequency_Hz"]
        if a.shape != (len(hz), len(channels)) or not np.isfinite(a).all():
            raise ValueError("expected a projected value for each mode and channel")
        matrices.append(a)
        if not target or any(type(i) is not int or i < 0 for i in target):
            raise ValueError("expected nonnegative target indices")
        if max(target) >= len(hz)-1:
            raise ValueError("need an upper neighbor to check cluster separation")
        if any(abs(hz[i]-f) <= case["cluster_Hz"] for i in target
               for j, f in enumerate(hz) if j not in target):
            raise ValueError("target splits a returned cluster")
    predicted, current = matrices
    measured = dict(zip(names, current[target]))
    for name, layout in case["layouts"].items():
        if not layout or len(set(layout)) != len(layout) or not set(layout) <= channels.keys():
            raise ValueError("expected distinct named sensors")
        group = dict(predicted=target, observed=names, rank_rtol=case["rank_rtol"],
                     channel_noise=case["noise_m2"],
                     holdout=[k for k in channels if k not in layout])
        rows[name] = _compare(group, predicted, measured, channels,
                              first["frequency_Hz"], case["cluster_Hz"])
    return dict(layouts=rows, projections_equal=first["projected"] == second["projected"],
                frequencies_equal=first["frequency_Hz"] == second["frequency_Hz"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    current = snapshot(loads(args.project.read_text())["case"])
    if args.reference:
        current = compare(loads(args.reference.read_text()), current)
    print(json.dumps(current, allow_nan=False))
