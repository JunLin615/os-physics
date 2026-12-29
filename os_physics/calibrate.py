"""Estimate positive thermal link conductances from independent thermometer data."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from . import thermal


def solve(model, link_indices, observations, source, rank_rtol=1e-7):
    """Weighted least squares in log-conductance. All temperatures are in K."""
    if not isinstance(source, str) or not source.strip():
        raise ValueError("provide observation source, including synthetic or measured origin")
    if not 0 < rank_rtol < 1:
        raise ValueError("rank_rtol must be between 0 and 1")
    args = model.copy()
    if args.pop("kind", "thermal") != "thermal":
        raise ValueError("use a thermal model")
    metadata = args.pop("metadata", {})
    links = args.pop("links")
    if (not link_indices or any(type(i) is not int or not 0 <= i < len(links) for i in link_indices)
            or len(set(link_indices)) != len(link_indices)):
        raise ValueError("select unique zero-based link_indices")
    if any(len(links[i]) != 3 for i in link_indices):
        raise ValueError("fit only constant [i, j, G] links")
    initial = np.array([links[i][2] for i in link_indices], dtype=float)
    if not np.isfinite(initial).all() or np.any(initial <= 0):
        raise ValueError("provide positive finite initial conductances")
    base = thermal.solve(links=links, **args)
    times = base.get("times_s")
    n = len(base["temperature_K"])
    locations, held_out = [], []
    for row in observations:
        required = {"node", "temperature_K", "sigma_K"}
        if times is not None:
            required.add("time_s")
        if not required <= row.keys() or row.keys() - required - {"holdout"}:
            raise ValueError(f"expected {sorted(required)} and optional holdout")
        node = row["node"]
        if type(node) is not int or not 0 <= node < n:
            raise ValueError("invalid thermometer node")
        values = [row["temperature_K"], row["sigma_K"]]
        if not np.isfinite(values).all() or min(values) <= 0:
            raise ValueError("temperature_K and sigma_K must be positive and finite")
        if times is not None and row["time_s"] not in times:
            raise ValueError("include every observation time_s in model times_s")
        locations.append((times.index(row["time_s"]) if times is not None else 0, node))
        flag = row.get("holdout", False)
        if type(flag) is not bool:
            raise ValueError("holdout must be boolean")
        held_out.append(flag)
    train = ~np.asarray(held_out, dtype=bool)
    if not train.any():
        raise ValueError("provide at least one training observation")
    observed = np.array([r["temperature_K"] for r in observations])
    sigma = np.array([r["sigma_K"] for r in observations])

    def predict(log_ratio):
        trial = list(links)
        for i, g in zip(link_indices, initial*np.exp(log_ratio)):
            trial[i] = [links[i][0], links[i][1], float(g)]
        result = thermal.solve(links=trial, **args)
        states = result.get("history_K", [result["temperature_K"]])
        return np.array([states[t][j] for t, j in locations])

    def residual(z):
        return (predict(z)[train] - observed[train])/sigma[train]

    fit = least_squares(residual, np.zeros(len(initial)), jac="3-point")
    if not fit.success:
        raise ValueError(f"conductance fit failed: {fit.message}")
    g = initial * np.exp(fit.x)
    # Derivatives of standardized predictions with respect to log(G/G_initial).
    _, s, vt = np.linalg.svd(fit.jac, full_matrices=False)
    rank = int(np.count_nonzero(s > rank_rtol*s[0]))
    identifiable = rank == len(initial)
    covariance = None
    std = None
    condition = None
    if identifiable:
        condition = float(s[0]/s[-1])
        factor = g[:, None]*vt.T/s
        covariance = factor @ factor.T
        std = np.sqrt(np.diag(covariance)).tolist()
        covariance = covariance.tolist()
    predicted = predict(fit.x)
    errors = predicted - observed
    rows = [dict(row, predicted_K=float(p), error_K=float(e), normalized_error=float(e/sd))
            for row, p, e, sd in zip(observations, predicted, errors, sigma)]
    return dict(source=source, model_metadata=metadata, link_indices=list(link_indices),
                initial_W_K=initial.tolist(), conductance_W_K=g.tolist(), std_W_K=std,
                covariance_W2_K2=covariance, locally_identifiable=identifiable,
                singular_values=s.tolist(), rank=rank, rank_rtol=rank_rtol, condition=condition,
                chi_square=float(fit.fun @ fit.fun), degrees_of_freedom=int(train.sum())-rank,
                evaluations=fit.nfev, termination=fit.message, observations=rows,
                holdout_rmse_K=float(np.sqrt(np.mean(errors[~train]**2))) if (~train).any() else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    args = parser.parse_args()
    try:
        case = json.loads(args.case.read_text(encoding="utf-8"))
        print(json.dumps(solve(**case), allow_nan=False))
    except (ValueError, KeyError, TypeError, ArithmeticError, OSError, RuntimeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
