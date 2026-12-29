"""Separate the effect of transferring an initial field from resolving a warm root."""
import argparse
import json

import numpy as np

from .shoe_absolute import absolute
from .shoe_face import study
from .shoe_face_mesh import prolong, hot_area
from .shoe_schedule import pulses
from .shoe_tree import FAILURES
from .shoe_turn import substitute


def follow(initial_K, divisions, step_s, fraction, hold_s, method, rtol):
    """Test a prescribed field without requiring that it solves the warm step."""
    field = dict(end_K=initial_K, step_s=step_s, consistent_fraction=fraction)
    try:
        field["substitution_J"] = substitute(field, divisions)
        field["above_bath_m2"] = hot_area(np.asarray(initial_K)-300, divisions)
    except FAILURES as exc:
        field["check_unresolved"] = str(exc)
    row = pulses(initial_K, hold_s, 0., 0., cycles=1, method=method,
                 rtol=rtol, divisions=divisions, fraction=fraction)[0]
    field["pulse"] = row
    maxima = [max(initial_K)] + [max(h["end_K"]) for h in row["holds"]]
    field["maxima_K"] = maxima
    field["return_status"] = classify(row, maxima)
    return field


def classify(row, maxima):
    """Check the warm interval separately from the trailing cold hold."""
    if len(maxima) >= 3 and maxima[0] > 320 and maxima[1] < 320 and maxima[2] > 320:
        return "witness_at_edges"
    if row.get("final", {}).get("hot", {}).get("duration_s", [None, None])[1] == 0:
        return "no_hot_time_on_interpolant"
    if len(row["holds"]) >= 2:
        warm = row["holds"][1]
        if "hot" in warm and warm["hot"]["duration_s"][1] == 0:
            return "no_hot_time_during_warm_pulse"
    return "unresolved"


def compare(seed_K, divisions, *, step_s=5., fraction=.5, hold_s=.00096,
            method="DOP853", rtol=1e-9):
    """Restart each mesh both from its local roots and from the same P1 field."""
    meshes = {}
    for n in dict.fromkeys([1, *divisions]):
        mesh = meshes[n] = dict(branches={})
        try:
            mesh["search"] = absolute(seed_K, step_s, n, fraction)
        except FAILURES as exc:
            mesh["search_unresolved"] = str(exc)
        for label in ("detached", "lower", "upper"):
            branch = mesh["branches"][label] = {}
            for key, source in (("native", mesh), ("transferred", meshes[1])):
                if n == 1 and key == "transferred":
                    continue
                state = source.get("search", {}).get("target", {}).get(label, {})
                if "end_K" not in state:
                    branch[key] = dict(unresolved=state.get("unresolved", "missing initial root"))
                    continue
                try:
                    initial = state["end_K"]
                    if key == "transferred":
                        initial = prolong(initial, n).tolist()
                    branch[key] = follow(initial, n, step_s, fraction, hold_s, method, rtol)
                except FAILURES as exc:
                    branch[key] = dict(unresolved=str(exc))
    return meshes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--divisions", type=int, nargs="+", default=[2, 3])
    parser.add_argument("--step-s", type=float, default=5.)
    parser.add_argument("--fraction", type=float, default=.5)
    parser.add_argument("--hold-s", type=float, default=.00096)
    parser.add_argument("--method", choices=["DOP853", "Radau"], default="DOP853")
    parser.add_argument("--rtol", type=float, default=1e-9)
    args = parser.parse_args()
    seed = study()["trials"][2]
    result = dict(settings=vars(args), seed=seed)
    if "end_K" in seed:
        result["meshes"] = compare(seed["end_K"], **vars(args))
    print(json.dumps(result, allow_nan=False))
