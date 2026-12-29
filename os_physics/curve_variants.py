"""Refit one common material table on weighted intervals before combining uncertainty."""
from copy import deepcopy
import csv
import io
import math

import numpy as np

from .material_table import _columns


def _window(case, first, last, table):
    model = case["model"]
    if (model.get("kind") != "material_table" or "restraint" not in model
            or (model.get("source"), model.get("csv_text")) != table):
        raise ValueError("all experiments and forecasts must use the same restraint table")
    stream = io.StringIO()
    writer = csv.writer(stream)
    header, *rows = csv.reader(io.StringIO(model["csv_text"].strip()), strict=True)
    writer.writerow(header)
    writer.writerows(rows[first:last+1])
    model["csv_text"] = stream.getvalue()
    model["restraint"]["sources"] = {k: deepcopy(v) for k,v in model["restraint"]["sources"].items()}
    for source in model["restraint"]["sources"].values():
        for key in ("E_Pa", "length_ratio", "table_K"):
            if key in source:
                if not isinstance(source[key], list) or len(source[key]) != len(rows):
                    raise ValueError(f"{key} needs one loading per original table row")
                source[key] = source[key][first:last+1]


def compare(variants, source, initial, experiments, forecasts, **options):
    from .identify import solve
    if (not isinstance(variants, dict) or not variants or not isinstance(experiments, list)
            or not experiments or (forecasts is not None and not isinstance(forecasts, list))):
        raise ValueError("provide named curve_variants and experiment lists")
    model = experiments[0]["model"]
    table = model.get("source"), model.get("csv_text")
    temperatures = _columns(*table)["T_K"]
    if not np.isfinite(temperatures).all() or temperatures[0] <= 0 or np.any(np.diff(temperatures)<=0):
        raise ValueError("need increasing positive table temperatures")
    weights = []
    for name, row in variants.items():
        if (not isinstance(name, str) or not name.strip() or not isinstance(row, dict)
                or set(row) != {"first", "last", "probability"}
                or any(type(row[k]) is not int for k in ("first","last"))
                or not 0 <= row["first"] <= row["last"]-2 < len(temperatures)-2
                or type(row["probability"]) not in (int,float) or not 0 < row["probability"] <= 1):
            raise ValueError("each variant needs a valid inclusive first and last row and positive probability")
        weights.append(row["probability"])
    if not math.isclose(sum(weights), 1., rel_tol=1e-12):
        raise ValueError("curve probabilities must sum to one")
    w = np.array(weights)/sum(weights)
    fits = []
    for name, row in variants.items():
        first, last = row["first"], row["last"]
        # Runs may reuse a model object. Copy individually to slice each table once.
        runs = [deepcopy(run) for run in experiments]
        future = None if forecasts is None else [deepcopy(run) for run in forecasts]
        try:
            for run in runs + (future or []):
                _window(run, first, last, table)
            result = solve(source, initial, runs, forecasts=future, **options)
            if not result["locally_identifiable"]:
                raise ValueError("unresolved parameters, inspect the individual fit")
        except (ValueError, KeyError, TypeError, ArithmeticError) as exc:
            raise ValueError(f"curve variant {name}: {exc}") from exc
        fits.append(dict(name=name, range_K=temperatures[[first,last]].tolist(),
                         probability=row["probability"], fit=result))

    estimates = np.array([item["fit"]["estimates"] for item in fits])
    center = estimates[0] + w @ (estimates-estimates[0])
    delta = estimates-center
    between = (delta.T*w) @ delta
    within = np.einsum("i,ijk->jk", w, [item["fit"]["covariance"] for item in fits])
    holdout = []
    for rows in zip(*(item["fit"]["holdout"] for item in fits)):
        errors = np.array([r["error"] for r in rows])
        mean = float(w@errors)
        spread = float(w@(errors-mean)**2)
        noise = float(w@np.square([r["prediction_std"] for r in rows]))
        holdout.append(dict(experiment=rows[0]["experiment"], unit=rows[0]["unit"],
                            error=mean, between_std=math.sqrt(spread), within_std=math.sqrt(noise),
                            prediction_std=math.sqrt(spread+noise)))
    return dict(source=source, parameters=result["parameters"], units=result["units"],
                variants=fits, estimates=center.tolist(), within_covariance=within.tolist(),
                between_covariance=between.tolist(), covariance=(within+between).tolist(),
                std=np.sqrt((within+between).diagonal()).tolist(), holdout=holdout)
