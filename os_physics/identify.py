"""Fit shared thermal conductances or Rayleigh damping across experiments."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import re

import numpy as np
from scipy.optimize import least_squares

from . import solve as forward
from .study import read


_DAMPING = {"mass_damping_per_s": "1/s", "stiffness_damping_s": "s"}


def _bind(model, key):
    if model["kind"] == "dynamic" and key in _DAMPING:
        return model, key, _DAMPING[key]
    if model["kind"] == "thermal" and re.fullmatch(r"links/(0|[1-9][0-9]*)/2", key):
        link = read(model, key[:-2])
        if isinstance(link, list) and len(link) == 3:
            return link, 2, "W/K"
    raise ValueError(f"invalid binding {key}, use constant links/i/2 or Rayleigh terms")


def _unit(kind, path):
    if kind == "thermal":
        if re.fullmatch(r"temperature_K/\d+|history_K/\d+/\d+", path):
            return "K"
    else:
        match = re.fullmatch(
            r"(relative|absolute_accel)(?:_real|_imag)?_m_rad(_s2)?/\d+/\d+/([012])", path)
        if match and bool(match[2]) == (match[1] == "absolute_accel"):
            return ("rad" if match[3] == "2" else "m") + ("/s²" if match[2] else "")
    raise ValueError(f"unsupported observation path {path}")


def _number(x):
    return type(x) in (float, int) and np.isfinite(x)


def solve(source, initial, experiments, rank_rtol=1e-7, rank_atol=0.0):
    """Known independent SI errors. Entire experiments are held out together."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe synthetic or measured source and uncertainty basis")
    if not (_number(rank_rtol) and 0 < rank_rtol < 1 and _number(rank_atol) and rank_atol >= 0):
        raise ValueError("require 0 < rank_rtol < 1 and rank_atol >= 0")
    if not isinstance(initial, dict) or not initial or not all(
            isinstance(k, str) and k.strip() and _number(v) and v > 0 for k, v in initial.items()):
        raise ValueError("provide named positive finite initial estimates")
    names = list(initial)
    start = np.array(list(initial.values()), dtype=float)
    roles, runs, labels = {}, [], set()
    for run in deepcopy(experiments):
        if not isinstance(run, dict) or set(run) != {
                "name", "model", "bindings", "observations", "holdout"}:
            raise ValueError("each run needs name, model, bindings, observations and holdout")
        label, model, held = run["name"], run["model"], run["holdout"]
        if not isinstance(label, str) or not label.strip() or label in labels or type(held) is not bool:
            raise ValueError("use unique experiment names and boolean holdout")
        labels.add(label)
        targets = []
        for path, name in run["bindings"].items():
            obj, key, unit = _bind(model, path)
            role = ("conductance" if unit == "W/K" else path, unit)
            if name not in initial or roles.setdefault(name, role) != role:
                raise ValueError(f"unknown parameter or inconsistent physical role for {name}")
            targets.append((obj, key, names.index(name)))
        if not targets or not run["observations"]:
            raise ValueError("include bindings and observations in every experiment")
        rows = []
        for row in run["observations"]:
            if not isinstance(row, dict) or set(row) != {"path", "value", "sigma"}:
                raise ValueError("each observation needs path, value and sigma")
            unit = _unit(model["kind"], row["path"])
            if not (_number(row["value"]) and _number(row["sigma"]) and row["sigma"] > 0):
                raise ValueError("observations need finite values and positive finite sigma")
            if unit == "K" and row["value"] <= 0:
                raise ValueError("temperature must be positive in K")
            rows.append(dict(row, experiment=label, holdout=held, unit=unit))
        runs.append((held, model, targets, rows))
    if roles.keys() != initial.keys() or not any(not r[0] for r in runs):
        raise ValueError("bind every parameter and include training data")

    def predict(z, held):
        physical = start*np.exp(z)
        if not np.isfinite(physical).all() or np.any(physical <= 0):
            raise ValueError("parameter overflow or underflow, check initial estimates")
        output = []
        for flag, model, targets, rows in runs:
            if flag == held:
                for obj, key, index in targets:
                    obj[key] = float(physical[index])
                result = forward(model)
                output.extend(read(result, r["path"]) for r in rows)
        return np.asarray(output, dtype=float)

    def observations(held):
        return [row for flag, _, _, rows in runs if flag == held for row in rows]

    train, check = observations(False), observations(True)
    values = np.array([r["value"] for r in train])
    sigma = np.array([r["sigma"] for r in train])
    fit = least_squares(lambda z: (predict(z, False)-values)/sigma,
                        np.zeros(len(names)), jac="3-point")
    if not fit.success:
        raise ValueError(f"fit failed: {fit.message}")
    params = start*np.exp(fit.x)
    _, s, vt = np.linalg.svd(fit.jac, full_matrices=False)
    rank = int(np.count_nonzero(s > max(rank_atol, rank_rtol*s[0])))
    full = rank == len(names)
    covariance = std = condition = None
    if full:
        condition = float(s[0]/s[-1])
        factor = vt.T / s
        physical_factor = params[:, None]*factor
        covariance = physical_factor @ physical_factor.T
        std = np.sqrt(np.diag(covariance)).tolist()
        covariance = covariance.tolist()
    for rows, held in ((train, False), (check, True)):
        prediction = predict(fit.x, held)
        for row, p in zip(rows, prediction):
            error = float(p) - row["value"]
            row.update(predicted=float(p), error=error, normalized_error=error/row["sigma"])
    if check and full:
        steps = np.cbrt(np.finfo(float).eps)*np.maximum(1, abs(fit.x))
        jac = np.column_stack([(predict(fit.x+d, True)-predict(fit.x-d, True))/(2*h)
                               for d, h in zip(np.diag(steps), steps)])
        for row, sd in zip(check, np.linalg.norm(jac @ factor, axis=1)):
            total = float(np.hypot(sd, row["sigma"]))
            row.update(parameter_std=float(sd), prediction_std=total,
                       prediction_z=row["error"]/total)
    return dict(source=source, parameters=names, units=[roles[k][1] for k in names],
                initial=start.tolist(), estimates=params.tolist(), std=std, covariance=covariance,
                rank=rank, locally_identifiable=full, rank_rtol=rank_rtol, rank_atol=rank_atol,
                singular_values=s.tolist(), condition=condition, evaluations=fit.nfev,
                termination=fit.message, chi_square=float(fit.fun @ fit.fun),
                degrees_of_freedom=len(train)-rank, training=train, holdout=check)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    try:
        case = json.loads(args.case.read_text(encoding="utf-8"))
        print(json.dumps(solve(**case), allow_nan=False))
    except (ValueError, KeyError, TypeError, ArithmeticError, OSError, RuntimeError,
            AttributeError, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
