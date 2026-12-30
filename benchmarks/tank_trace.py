"""Locate the first dependency-sensitive least squares evaluation."""
import argparse
import json
from pathlib import Path

from os_physics.field_changes import compare
from os_physics.project import loads
from os_physics.tank_scale import solve


def trace(case):
    result = solve(**case, return_fit_trace=True)
    return dict(case=case, parameter_order=result["parameter_order"],
                outcome=result["status"], **result["fit_trace"])


def contrast(first, second):
    """Separate changes at identical parameters from different optimizer paths."""
    if first["case"] != second["case"] or first["parameter_order"] != second["parameter_order"]:
        raise ValueError("require identical tank case and parameter order")
    a, b = first["evaluations"], second["evaluations"]
    report = dict(counts=[len(a), len(b)], outcomes=[first["outcome"], second["outcome"]],
                  parameter_order=first["parameter_order"], first_change=None,
                  first_step_change=None, shared_parameter_prefix=0,
                  final_changes=compare(first["solution"], second["solution"]),
                  solver_status=[first["status"], second["status"]],
                  active_bounds=[first["active_bounds"], second["active_bounds"]])
    for i, (left, right) in enumerate(zip(a, b)):
        moved = left["log_parameters"] != right["log_parameters"]
        if report["first_change"] is None and left != right:
            report["first_change"] = dict(index=i, identical_parameters=not moved,
                                          changes=compare(left, right))
        if moved:
            report["first_step_change"] = dict(index=i, changes=compare(
                left["log_parameters"], right["log_parameters"]))
            break
        report["shared_parameter_prefix"] += 1
    if len(a) != len(b) and report["first_change"] is None:
        report["first_change"] = dict(index=min(len(a), len(b)), missing_evaluation=True)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    current = trace(loads(args.project.read_text())["case"])
    if args.reference:
        current = contrast(loads(args.reference.read_text()), current)
    print(json.dumps(current, allow_nan=False))
