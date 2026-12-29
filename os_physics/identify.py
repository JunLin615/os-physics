"""Fit shared support and damping parameters across experiments."""
import argparse
from copy import deepcopy
import json
from math import fsum
from pathlib import Path
import re

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.special import expit

from . import solve as forward
from .study import read


_SLOPE_UNITS = {"1/N", "N/K", "1/Pa", "Pa/K", "1/K", "1/K²", "J/(m³ K²)", "W/(m K²)"}
_MATERIAL_UNITS = _SLOPE_UNITS | {"Pa", "K", "m²", "W/K", "J/K", "W/(m K)", "J/(m³ K)"}
_DAMPING = {"mass_damping_per_s": "1/s", "stiffness_damping_s": "s"}


def _bind(model, key):
    if model["kind"] == "material_table":
        if key == "restraint/thermometer_bias_K" and _number(read(model, key)):
            return model["restraint"], "thermometer_bias_K", "K"
        if key == "restraint/linearity/quadratic_per_N" and _number(read(model, key)):
            return model["restraint"]["linearity"], "quadratic_per_N", "1/N"
        if key in ("restraint/tare/zero_N", "restraint/tare/drift_N_K") and _number(read(model, key)):
            field = key.split("/")[-1]
            return model["restraint"]["tare"], field, "N" if field == "zero_N" else "N/K"
        if key == "restraint/force_gain" and _number(read(model, key)):
            return model["restraint"], "force_gain", "1"
        match = re.fullmatch(r"restraint/(mount_K|final_K|area_m2)/(0|[1-9][0-9]*)", key)
        if match and _number(read(model, key)):
            values = model["restraint"][match[1]]
            if isinstance(values, list):
                return values, int(match[2]), "m²" if match[1] == "area_m2" else "K"
    if model["kind"] in ("assembly", "transmission"):
        reference = "reference_K" if model["kind"] == "assembly" else "case/thermal/reference_K"
        if key == reference and _number(read(model, key)):
            target = model if key == "reference_K" else model["case"]["thermal"]
            return target, "reference_K", "K"
        prefix = "structure" if model["kind"] == "assembly" else "case"
        if (re.fullmatch(rf"{prefix}/strain_gauges/[^/]+/calibration/(zero_strain|drift_per_K)", key)
                and _number(read(model, key))):
            parent, field = key.rsplit("/", 1)
            return read(model, parent), field, "1" if field == "zero_strain" else "1/K"
        if re.fullmatch(rf"{prefix}/strain_gauges/[^/]+/offset_rad", key) and _number(read(model, key)):
            return read(model, key.rsplit("/", 1)[0]), "offset_rad", "rad"
    if model["kind"] == "transmission":
        if re.fullmatch(r"case/anchors/[^/]+/pressure_Pa", key) and _number(read(model, key)):
            return read(model, key.rsplit("/", 1)[0]), "pressure_Pa", "Pa"
        if key == "pressure_optic/dn_per_Pa" and _number(read(model, key)):
            return model["pressure_optic"], "dn_per_Pa", "1/Pa"
        if key == "dn_per_K":
            return model, key, "1/K"
        if re.fullmatch(r"case/materials/[^/]+/(alpha_per_K|E_Pa|nu)", key) and _number(read(model, key)):
            parent, field = key.rsplit("/", 1)
            return read(model, parent), field, {"E_Pa": "Pa", "nu": "1", "alpha_per_K": "1/K"}[field]
    if model["kind"] == "support_drive":
        if key == "exposure/far_offset_s":
            return model["exposure"], "far_offset_s", "s"
        if key == "stiffness_s":
            return model, key, "s"
        for group, field, unit in (("springs", "stiffness_N_m", "N/m"),
                                   ("delays", "delay_s", "s")):
            if re.fullmatch(rf"{group}/(0|[1-9][0-9]*)/{field}", key):
                return read(model, key.rsplit("/", 1)[0]), field, unit
    if model["kind"] == "dynamic" and key in _DAMPING:
        return model, key, _DAMPING[key]
    if model["kind"] == "thermal":
        capacity = re.fullmatch(r"capacity_J_K/(0|[1-9][0-9]*)", key)
        if capacity and model.get("times_s") is not None:
            node = int(capacity[1])
            if node in map(int, model.get("fixed_K") or {}):
                raise ValueError("cannot identify capacity at a prescribed temperature")
            if isinstance(model.get("capacity_J_K"), list) and _number(read(model, key)):
                return model["capacity_J_K"], node, "J/K"
        if re.fullmatch(r"convection/(0|[1-9][0-9]*)/1", key):
            bath = read(model, key[:-2])
            if isinstance(bath, list) and len(bath) == 3 and _number(bath[1]):
                return bath, 1, "W/K"
    if model["kind"] == "thermal" and re.fullmatch(r"links/(0|[1-9][0-9]*)/2", key):
        link = read(model, key[:-2])
        if isinstance(link, list) and len(link) == 3:
            return link, 2, "W/K"
    if model["kind"] in ("thermal", "assembly") and model.get("times_s") is None:
        if re.fullmatch(r"fixed_K/(0|[1-9][0-9]*)", key) and _number(read(model, key)):
            return model["fixed_K"], key.split("/")[1], "K"
    if model["kind"] == "assembly":
        if (model.get("times_s") is not None
                and re.fullmatch(r"thermometers/[^/]+/readout/tau_s", key)
                and _number(read(model, key))):
            return read(model, key.rsplit("/", 1)[0]), "tau_s", "s"
        if (model.get("times_s") is not None
                and re.fullmatch(r"fixed_K/(0|[1-9][0-9]*)/[1-9][0-9]*", key)):
            parent, sample = key.rsplit("/", 1)
            values = read(model, parent)
            if isinstance(values, list) and _number(read(model, key)):
                return values, int(sample), "K"
        for prefix, unit in (
            ("capacity_J_m3K", "J/(m³ K)"),
            ("capacity_law/slope_J_m3K2", "J/(m³ K²)"),
            ("conductivity_law/slope_W_mK2", "W/(m K²)"),
        ):
            if re.fullmatch(rf"{prefix}/(0|[1-9][0-9]*)", key):
                values = read(model, prefix)
                index = int(key.rsplit("/", 1)[1])
                if isinstance(values, list) and index < len(values) and _number(values[index]):
                    return values, index, unit
                raise ValueError(f"{key} needs an existing scalar material entry")
        if re.fullmatch(r"conductivity_W_mK/(0|[1-9][0-9]*)", key):
            index = int(key.split("/")[1])
            values = model["conductivity_W_mK"]
            if isinstance(values, list) and index < len(values):
                if not _number(values[index]):
                    raise ValueError("scalar binding would replace a tensor, bind a principal_W_mK entry")
                return values, index, "W/(m K)"
        if re.fullmatch(r"conductivity_W_mK/(0|[1-9][0-9]*)/principal_W_mK/[012]", key):
            parent, index = key.rsplit("/",1)
            values = read(model,parent)
            if isinstance(values, list) and len(values) == 3:
                return values, int(index), "W/(m K)"
        if re.fullmatch(r"conductivity_law/slope_W_mK2/(0|[1-9][0-9]*)/principal_W_mK2/[012]", key):
            parent, index = key.rsplit("/", 1)
            values = read(model, parent)
            if isinstance(values, list) and len(values) == 3 and _number(values[int(index)]):
                return values, int(index), "W/(m K²)"
        if re.fullmatch(r"((conductivity_W_mK|conductivity_law/slope_W_mK2)/(0|[1-9][0-9]*)|"
                        r"structure/materials/(0|[1-9][0-9]*)/(principal_expansion|elasticity|alpha_law|stiffness_law))"
                        r"/rotvec_rad/[012]", key):
            parent, index = key.rsplit("/", 1)
            values = read(model, parent)
            if isinstance(values, list) and len(values) == 3:
                return values, int(index), "rad"
        if re.fullmatch(r"thermal_baths/(0|[1-9][0-9]*)/h_W_m2K", key):
            target = read(model, key.rsplit("/", 1)[0])
            return target, "h_W_m2K", "W/(m² K)"
        if re.fullmatch(r"structure/materials/(0|[1-9][0-9]*)/(E_Pa|alpha_per_K|nu)", key):
            parent, field = key.rsplit("/", 1)
            if _number(read(model, key)):
                return read(model, parent), field, {"E_Pa": "Pa", "nu": "1", "alpha_per_K": "1/K"}[field]
        if re.fullmatch(r"structure/materials/(0|[1-9][0-9]*)/principal_expansion/alpha_per_K/[012]", key):
            parent, index = key.rsplit("/", 1)
            values = read(model, parent)
            if isinstance(values, list) and len(values) == 3 and _number(values[int(index)]):
                return values, int(index), "1/K"
        if re.fullmatch(r"structure/materials/(0|[1-9][0-9]*)/"
                        r"(stiffness_law/slope_per_K|alpha_law/slope_per_K2)", key):
            parent, field = key.rsplit("/", 1)
            if _number(read(model, key)):
                return read(model, parent), field, "1/K" if field == "slope_per_K" else "1/K²"
        if re.fullmatch(r"structure/materials/(0|[1-9][0-9]*)/alpha_law/slope_per_K2/[012]", key):
            parent, index = key.rsplit("/", 1)
            values = read(model, parent)
            if isinstance(values, list) and len(values) == 3 and _number(values[int(index)]):
                return values, int(index), "1/K²"
        if re.fullmatch(r"structure/materials/(0|[1-9][0-9]*)/stiffness_law/slope_Pa_K/[0-5]/[0-5]", key):
            parent, row, col = key.rsplit("/", 2)
            matrix = read(model, parent)
            i, j = int(row), int(col)
            if i > j:
                raise ValueError("bind the upper triangle of slope_Pa_K only")
            if (not isinstance(matrix, list) or len(matrix) != 6
                    or any(not isinstance(r, list) or len(r) != 6 for r in matrix)
                    or not _number(matrix[i][j]) or not _number(matrix[j][i])
                    or matrix[i][j] != matrix[j][i]):
                raise ValueError("slope_Pa_K binding needs a symmetric numeric pair")
            return matrix[i], j, "Pa/K"
        if re.fullmatch(r"structure/stops/(0|[1-9][0-9]*)/(gap_m|rest_m|stiffness_N_m3)", key):
            parent, field = key.rsplit("/",1)
            if _number(read(model,key)):
                return read(model,parent),field,"m" if field in ("gap_m","rest_m") else "N/m³"
        if re.fullmatch(r"structure/foundations/(0|[1-9][0-9]*)/(normal|tangent|stiffness)_N_m3", key):
            parent, field = key.rsplit("/", 1)
            return read(model, parent), field, "N/m³"
    raise ValueError(f"invalid binding {key}, check link, bath, foundation or Rayleigh terms")


_CHORD = re.compile(r"structure/chord_y_rad/(\d+)/(\d+)")
_SLOPE = re.compile(r"structure/delta_y_rad/(\d+)/(\d+)/(\d+)")


def _observe(model, result, path):
    if path.startswith("input/"):
        return read(model, path[6:])
    match = _SLOPE.fullmatch(path) or _CHORD.fullmatch(path)
    if not match:
        return read(result, path)
    nodes = model["structure"]["nodes_m"]
    ids = [int(i) for i in match.groups()]
    if max(ids) >= len(nodes):
        raise ValueError(f"{path} requires existing vertex indices")
    points = np.asarray([nodes[i] for i in ids], dtype=float)
    dx = np.diff(points[:, 0])
    if np.any(dx <= 0) or np.any(points[:, 1:] != points[0, 1:]):
        raise ValueError(f"{path} needs increasing x at equal y and z in the reference frame")
    heights = [result["structure"]["displacement_m"][i][2] for i in ids]
    if len(ids) == 2:
        return float((heights[0]-heights[1])/dx[0])
    left, right = -np.diff(heights)/dx
    return float(right-left)


def _unit(kind, path):
    if kind == "material_table":
        if path == "input/restraint/force_gain":
            return "1"
        match = re.fullmatch(
            r"(input/restraint/(?:mount_K|final_K|area_m2)|restraint/(?:corrected_K|reaction_N|indicated_N|standard_indicated_N|unloaded_N|free_strain))/[0-9]+", path)
        if match:
            return {"corrected_K": "K", "mount_K": "K", "final_K": "K", "area_m2": "m²", "reaction_N": "N", "indicated_N": "N",
                    "standard_indicated_N": "N", "unloaded_N": "N", "free_strain": "1"}[match[1].split("/")[-1]]
    if kind in ("assembly", "transmission"):
        reference = "reference_K" if kind == "assembly" else "case/thermal/reference_K"
        if path == "input/"+reference:
            return "K"
        prefix = "structure/" if kind == "assembly" else ""
        gauge = re.fullmatch(rf"(?:snapshots/\d+/)?{prefix}strain_gauges/[^/]+/"
                             r"(strain|indicated_strain|elastic_strain|free_strain|stress_Pa)", path)
        if gauge:
            return "Pa" if gauge[1] == "stress_Pa" else "1"
    if kind == "transmission":
        if re.fullmatch(r"input/case/anchors/[^/]+/pressure_Pa", path):
            return "Pa"
        field = re.sub(r"^snapshots/\d+/", "", path)
        if re.fullmatch(r"samples/\d+/mean_pressure_Pa", field):
            return "Pa"
        if re.fullmatch(r"samples/\d+/(entrance_m|exit_m|pressure_path_m|thermo_optic_m|thickness_path_m|path_change_m)", field):
            return "m"
        if re.fullmatch(r"readout/(total|thickness|pressure|thermo_optic)/angle_rad/[01]", field):
            return "rad"
        if re.fullmatch(r"readout/(total|thickness|pressure|thermo_optic)/(piston_m|residual_m/\d+)", field):
            return "m"
    if kind == "support_drive":
        if re.fullmatch(r"samples/\d+/exposures/\d+/(near|far|difference)_m", path):
            return "m"
        if re.fullmatch(r"samples/\d+/exposures/\d+/reading_rad", path):
            return "rad"
        if re.fullmatch(r"samples/\d+/displacement_(real|imag)_m/\d+/[012]", path):
            return "m"
        if re.fullmatch(r"samples/\d+/reaction_(real|imag)_N/\d+", path):
            return "N"
    elif kind in ("thermal", "assembly"):
        if kind == "assembly":
            support = re.fullmatch(r"(?:snapshots/\d+/)?structure/(?:stop|roller)_resultants/\d+/"
                                   r"(normal_force_N|force_N/[012]|moment_Nm/[012]|energy_J)",path)
            if support:
                field = support[1].split("/")[0]
                return {"normal_force_N":"N","force_N":"N","moment_Nm":"N m","energy_J":"J"}[field]
        if kind == "assembly" and re.fullmatch(
                r"intervals/\d+/(stored_J|sink_J|thermostat_J/\d+|bath_J/\d+)", path):
            return "J"
        if kind == "assembly" and re.fullmatch(
                r"thermometers/[^/]+/(temperature_K|history_K/\d+|"
                r"readout/(history_K/\d+|windows/\d+/mean_K))", path):
            return "K"
        if kind == "assembly" and re.fullmatch(
                r"(snapshots/\d+/)?heat_sections/[^/]+/net_W", path):
            return "W"
        if kind == "assembly" and re.fullmatch(
                r"structure/((mid_)?reaction_N/\d+|foundation_resultants/\d+/force_N|"
                r"force_sections/[^/]+/(nodal_)?force_N)/[012]", path):
            return "N"
        if kind == "assembly" and re.fullmatch(
                r"structure/(foundation_resultants/\d+/|force_sections/[^/]+/(nodal_)?)moment_Nm/[012]", path):
            return "N m"
        if kind == "assembly" and (_SLOPE.fullmatch(path) or _CHORD.fullmatch(path)):
            return "rad"
        if kind == "assembly" and re.fullmatch(
                r"structure/(displacement_m/\d+|foundation_resultants/\d+/mean_displacement_m)/[012]", path):
            return "m"
        if kind == "assembly" and re.fullmatch(r"thermal_baths/\d+/mean_temperature_K", path):
            return "K"
        if re.fullmatch(r"temperature_K/\d+|history_K/\d+/\d+", path):
            return "K"
    else:
        match = re.fullmatch(
            r"(relative|absolute_accel)(?:_real|_imag)?_m_rad(_s2)?/\d+/\d+/([012])", path)
        if match and bool(match[2]) == (match[1] == "absolute_accel"):
            return ("rad" if match[3] == "2" else "m") + ("/s²" if match[2] else "")
    raise ValueError(f"unsupported observation path {path}")


def _readout(kind, row):
    if "path" in row:
        return _unit(kind, row["path"])
    weights = row["weights"]
    if (not isinstance(weights, dict) or not weights
            or any(not isinstance(path, str) or not _number(w) or w == 0
                   for path, w in weights.items())):
        raise ValueError("weights needs observation paths with nonzero finite coefficients")
    units = {_unit(kind, path) for path in weights}
    if len(units) != 1:
        raise ValueError("weighted observations must have the same unit")
    return units.pop()


def _reading(model, result, row):
    if "path" in row:
        return _observe(model, result, row["path"])
    return fsum(weight*_observe(model, result, path) for path, weight in row["weights"].items())


def _number(x):
    return type(x) in (float, int) and np.isfinite(x)


def _correlation(run, count):
    """Cholesky factor of a supplied within-run observation correlation."""
    if "correlation" not in run:
        return None
    matrix = np.asarray(run["correlation"], dtype=object)
    if matrix.shape != (count, count) or not all(_number(x) for x in matrix.flat):
        raise ValueError("correlation needs one finite row and column per observation")
    matrix = matrix.astype(float)
    if not (np.allclose(matrix, matrix.T, rtol=0, atol=1e-12)
            and np.allclose(np.diag(matrix), 1, rtol=0, atol=1e-12)
            and np.max(abs(matrix)) <= 1):
        raise ValueError("correlation must be symmetric with unit diagonal and entries in [-1,1]")
    matrix = (matrix + matrix.T)/2
    np.fill_diagonal(matrix, 1)
    try:
        return np.linalg.cholesky(matrix)
    except np.linalg.LinAlgError as exc:
        raise ValueError("correlation must be positive definite, remove redundant readings") from exc


def _whiten(values, rows, blocks):
    """Apply inverse sensor noise factors to a vector or a column stack."""
    sigma = np.array([r["sigma"] for r in rows])
    output = values / (sigma if values.ndim == 1 else sigma[:, None])
    for span, chol in blocks:
        output[span] = solve_triangular(chol, output[span], lower=True)
    return output


def solve(source, initial, experiments, rank_rtol=1e-7, rank_atol=0.0, diagnose_null=False,
          slope_scales=None, profiles=None, forecasts=None, designs=None, additional_starts=None,
          curve_variants=None):
    """Within-run correlations and shared sensor offsets. Entire experiments are held out together."""
    if curve_variants is not None:
        from .curve_variants import compare
        return compare(curve_variants, source, initial, experiments, forecasts,
                       rank_rtol=rank_rtol, rank_atol=rank_atol, diagnose_null=diagnose_null,
                       slope_scales=slope_scales, profiles=profiles, designs=designs,
                       additional_starts=additional_starts)
    if type(diagnose_null) is not bool:
        raise ValueError("diagnose_null must be boolean")
    if not isinstance(source, str) or not source.strip():
        raise ValueError("describe synthetic or measured source and uncertainty basis")
    if not (_number(rank_rtol) and 0 < rank_rtol < 1 and _number(rank_atol) and rank_atol >= 0):
        raise ValueError("require 0 < rank_rtol < 1 and rank_atol >= 0")
    if not isinstance(initial, dict) or not initial or not all(
            isinstance(k, str) and k.strip() and _number(v) for k, v in initial.items()):
        raise ValueError("provide named finite initial estimates")
    names = list(initial)
    start = np.array(list(initial.values()), dtype=float)
    roles, runs, labels = {}, [], set()
    blocks = {False: [], True: []}
    offsets = {False: 0, True: 0}
    def targets_for(model, bindings):
        targets = []
        for path, name in bindings.items():
            obj, key, unit = _bind(model, path)
            # Index, fractional stiffness and expansion slopes share units,
            # but the same fit parameter cannot stand for both.
            by_unit = unit in _MATERIAL_UNITS and key not in ("slope_per_K", "dn_per_K", "pressure_Pa", "drift_per_K", "thermometer_bias_K")
            role = (unit if by_unit else key, unit)
            if name not in initial or roles.setdefault(name, role) != role:
                raise ValueError(f"unknown parameter or inconsistent physical role for {name}")
            targets.append((obj, key, names.index(name)))
            if unit == "Pa/K":
                parent, row, col = path.rsplit("/", 2)
                if row != col:
                    targets.append((read(model, parent)[int(col)], int(row), names.index(name)))
        return targets

    for original in experiments:
        run = deepcopy(original)
        if not isinstance(run, dict) or set(run) - {"correlation"} != {
                "name", "model", "bindings", "observations", "holdout"}:
            raise ValueError("each run needs name, model, bindings, observations and holdout")
        label, model, held = run["name"], run["model"], run["holdout"]
        if not isinstance(label, str) or not label.strip() or label in labels or type(held) is not bool:
            raise ValueError("use unique experiment names and boolean holdout")
        labels.add(label)
        targets = targets_for(model, run["bindings"])
        if not targets or not run["observations"]:
            raise ValueError("include bindings and observations in every experiment")
        rows = []
        for row in run["observations"]:
            if not isinstance(row, dict) or set(row) - {"shared"} not in (
                    {"path", "value", "sigma"}, {"weights", "value", "sigma"}):
                raise ValueError("each observation needs path or weights, value and sigma")
            shared = row.get("shared", {})
            if not isinstance(shared, dict) or not all(
                    isinstance(k, str) and k.strip() and _number(v) for k, v in shared.items()):
                raise ValueError("shared needs named finite sensor loadings")
            unit = _readout(model["kind"], row)
            if not (_number(row["value"]) and _number(row["sigma"]) and row["sigma"] > 0):
                raise ValueError("observations need finite values and positive finite sigma")
            if unit == "K":
                weights = row["weights"].values() if "weights" in row else [1.]
                if (row["value"] <= 0 and min(weights) > 0) or (row["value"] >= 0 and max(weights) < 0):
                    raise ValueError("temperature must be positive in K before weighting")
            rows.append(dict(row, experiment=label, holdout=held, unit=unit))
        chol = _correlation(run, len(rows))
        if chol is not None:
            span = slice(offsets[held], offsets[held] + len(rows))
            blocks[held].append((span, chol))
        offsets[held] += len(rows)
        runs.append((held, model, targets, rows))
    if roles.keys() != initial.keys() or not any(not r[0] for r in runs):
        raise ValueError("bind every parameter and include training data")

    if forecasts is not None and not isinstance(forecasts, list):
        raise ValueError("forecasts must be a list")
    for original in forecasts or []:
        if not isinstance(original, dict) or set(original) != {"name", "model", "bindings", "readings"}:
            raise ValueError("each forecast needs name, model, bindings and readings")
        run = deepcopy(original)
        label, model = run["name"], run["model"]
        if not isinstance(label, str) or not label.strip() or label in labels:
            raise ValueError("use unique forecast and experiment names")
        labels.add(label)
        targets = targets_for(model, run["bindings"])
        if not targets or not run["readings"]:
            raise ValueError("include forecast bindings and readings")
        rows = []
        for row in run["readings"]:
            if not isinstance(row, dict) or set(row) not in ({"path"}, {"weights"}):
                raise ValueError("forecast readings need just path or weights")
            rows.append(dict(row, experiment=label, unit=_readout(model["kind"], row)))
        runs.append(("forecast", model, targets, rows))

    slopes = {k for k in names if roles[k][1] in _SLOPE_UNITS}
    scales = {} if slope_scales is None else slope_scales
    if (not isinstance(scales, dict) or scales.keys() != slopes
            or any(not _number(v) or v <= 0 for v in scales.values())):
        raise ValueError("slope_scales requires a positive physical scale for each fitted slope only")
    step = np.array([scales.get(k, 1.) for k in names])
    zero = np.array([roles[k][0] == "zero_strain" for k in names])
    step[zero] = 1e-6
    tare = np.array([roles[k][0] == "zero_N" for k in names])
    bias = np.array([roles[k][0] == "thermometer_bias_K" for k in names])
    rest = np.array([roles[k][0] == "rest_m" for k in names])
    step[rest] = 1e-6
    linear = zero | tare | bias | rest | np.array([roles[k][1] == "rad" or k in slopes for k in names])
    poisson = np.array([roles[k][0] == "nu" for k in names])
    log = ~(linear | poisson)
    if np.any((start[poisson] <= -1) | (start[poisson] >= .5)):
        raise ValueError("initial isotropic nu requires -1 < nu < 0.5")

    def ratio(nu):
        return np.log1p(nu)-np.log(.5-nu)

    origin = ratio(start[poisson])
    if np.any(start[log] <= 0):
        raise ValueError("log-coordinate initial estimates must be positive")

    if profiles is not None:
        if (not isinstance(profiles, dict) or not profiles or not profiles.keys() <= initial.keys()):
            raise ValueError("profiles needs named fitted parameters")
        for name, candidates in profiles.items():
            index = names.index(name)
            if (not isinstance(candidates, list) or not candidates
                    or not all(_number(v) and (linear[index] or (-1 < v < .5 if poisson[index] else v > 0))
                               for v in candidates)):
                raise ValueError(f"profiles requires finite candidates in the domain of {name}")

    def decode(z):
        physical = start + step*z
        physical[log] = start[log]*np.exp(z[log])
        physical[poisson] = 1.5*expit(origin+z[poisson])-1
        if (not np.isfinite(physical).all() or np.any(physical[log] <= 0)
                or np.any((physical[poisson] <= -1) | (physical[poisson] >= .5))):
            raise ValueError("parameter overflow or underflow, check initial estimates")
        return physical

    def predict(z, held):
        physical = decode(z)
        output = []
        for flag, model, targets, rows in runs:
            if flag == held:
                for obj, key, index in targets:
                    obj[key] = float(physical[index])
                result = forward(model)
                output.extend(_reading(model, result, r) for r in rows)
        return np.asarray(output, dtype=float)

    def observations(held):
        return [row for flag, _, _, rows in runs if flag == held for row in rows]

    train, check = observations(False), observations(True)
    values = np.array([r["value"] for r in train])
    sources = sorted({k for row in train + check for k in row.get("shared", {})})

    def loadings(rows):
        return np.array([[row.get("shared", {}).get(k, 0.) for k in sources]
                         for row in rows], dtype=float)

    if sources:
        # After local whitening the train covariance is I + B B'.
        B = _whiten(loadings(train), train, blocks[False])
        left, strengths, _ = np.linalg.svd(B, full_matrices=False)
        shrink = 1 / np.hypot(1., strengths) - 1

    def whiten_train(x):
        if not sources:
            return x
        projected = left.T @ x
        return x + left @ (shrink * projected if x.ndim == 1 else shrink[:, None] * projected)

    def residuals(z):
        return whiten_train(_whiten(predict(z, False)-values, train, blocks[False]))

    def optimize(point):
        result = least_squares(residuals, point, jac="3-point")
        if not result.success or not np.isfinite(result.cost):
            raise ValueError(f"fit failed: {result.message}")
        return result

    attempts = {}
    if additional_starts is None:
        fit = optimize(np.zeros(len(names)))
    else:
        if not isinstance(additional_starts,list) or not additional_starts:
            raise ValueError("additional_starts needs a nonempty list of parameter overrides")
        fit = None
        history = []
        for i,changes in enumerate([{},*additional_starts]):
            if i and (not isinstance(changes,dict) or not changes or not changes.keys() <= initial.keys()
                      or not all(_number(v) for v in changes.values())):
                raise ValueError(f"check parameter names and values in additional_starts[{i-1}]")
            guess = np.array([changes.get(k,initial[k]) for k in names],float)
            if (np.any(guess[log]<=0) or np.any(guess[poisson]<=-1) or np.any(guess[poisson]>=.5)):
                raise ValueError(f"start {i} outside fitted parameter domain")
            point = np.zeros(len(names))
            point[linear] = (guess[linear]-start[linear])/step[linear]
            point[log] = np.log(guess[log])-np.log(start[log])
            point[poisson] = ratio(guess[poisson])-origin
            row = dict(initial=guess.tolist())
            history.append(row)
            try:
                trial = optimize(point)
                spectrum = np.linalg.svd(trial.jac,compute_uv=False)
                rank = int(np.count_nonzero(spectrum > max(rank_atol,rank_rtol*spectrum[0])))
                row.update(status="solved",rank=rank,chi_square=float(2*trial.cost),
                           estimates=decode(trial.x).tolist(),evaluations=trial.nfev)
                if fit is None or trial.cost < fit.cost:
                    fit = trial
                    selected = i
            except (ValueError,ArithmeticError,RuntimeError) as exc:
                row.update(status="unresolved",reason=str(exc))
        if fit is None:
            raise ValueError("all starts unresolved: "+" | ".join(r["reason"] for r in history))
        attempts = dict(starts=history,selected_start=selected)
    params = decode(fit.x)
    derivative = np.where(linear, step, params)
    derivative[poisson] = (1+params[poisson])*(.5-params[poisson])/1.5
    u, s, vt = np.linalg.svd(fit.jac, full_matrices=False)
    rank = int(np.count_nonzero(s > max(rank_atol, rank_rtol*s[0])))
    full = rank == len(names)
    covariance = std = condition = None
    if full:
        condition = float(s[0]/s[-1])
        factor = vt.T / s
        physical_factor = derivative[:, None]*factor
        covariance = physical_factor @ physical_factor.T
        std = np.sqrt(np.diag(covariance)).tolist()
        covariance = covariance.tolist()
    for rows, held in ((train, False), (check, True)):
        prediction = predict(fit.x, held)
        for row, p in zip(rows, prediction):
            error = float(p) - row["value"]
            row.update(predicted=float(p), error=error, normalized_error=error/row["sigma"])
    holdout_chi_square = None
    diagnostics = {}
    coordinate = "mixed" if not log.all() else "log"
    if not log.all():
        diagnostics["fit_coordinates"] = [
            "µm" if roles[k][0] == "rest_m" else
            "microstrain" if roles[k][0] == "zero_strain" else
            "K" if roles[k][0] == "thermometer_bias_K" else
            "N" if roles[k][0] == "zero_N" else
            "nu_logit" if roles[k][0] == "nu" else
            "scaled_slope" if k in slopes else "rad" if flag else "log"
            for k, flag in zip(names, linear)]
        if slopes:
            diagnostics["slope_scales"] = scales.copy()
    if diagnose_null:
        # Thin SVD omits some right vectors for underdetermined fits.
        # Subtract the resolved projector to include all omitted directions.
        null = np.zeros((len(names), len(names)))
        if not full:
            null = np.eye(len(names)) - vt[:rank].T @ vt[:rank]
        diagnostics[f"unresolved_{coordinate}_projector"] = null.tolist()

    def gradients(rows, group, report_null=True):
        steps = np.cbrt(np.finfo(float).eps)*np.maximum(1, abs(fit.x))
        jac = np.column_stack([(predict(fit.x+d, group)-predict(fit.x-d, group))/(2*h)
                               for d, h in zip(np.diag(steps), steps)])
        if diagnose_null and report_null:
            for row, gradient in zip(rows, jac @ null):
                row[f"unresolved_{coordinate}_gradient"] = gradient.tolist()
                row[f"unresolved_{coordinate}_sensitivity"] = float(np.linalg.norm(gradient))
        return jac

    future = observations("forecast")
    if designs is not None and not future:
        raise ValueError("designs requires forecasts")
    if future:
        diagnostics.update(forecasts=future, forecast_covariance=None)
        for row, value in zip(future, predict(fit.x, "forecast")):
            row["predicted"] = float(value)
        if full or diagnose_null or designs is not None:
            jac = gradients(future, "forecast")
            if designs is not None:
                from ._measurement_design import compare
                diagnostics["designs"] = compare(
                    designs, (train, blocks[False]), gradients(train, False, False),
                    jac, derivative, rank_rtol, rank_atol)
            if full:
                effects = jac @ factor
                diagnostics["forecast_covariance"] = (effects @ effects.T).tolist()
                for row, sd in zip(future, np.linalg.norm(effects, axis=1)):
                    row["parameter_std"] = float(sd)
    if check and (full or diagnose_null):
        jac = gradients(check, True)
    if check and full:
        sensitivity = jac @ factor
        propagated = sensitivity
        if sources:
            # The fitted standardized modes have unit covariance and
            # cross-covariance D with the shared errors. Factor the
            # covariance of prediction minus measurement in that basis.
            D = u.T @ whiten_train(B)
            eig, vectors = np.linalg.eigh(np.eye(len(sources)) - D.T @ D)
            if eig.min() < -1e-9:
                raise ValueError("unstable shared covariance, check noise scales")
            W = loadings(check)
            propagated = np.column_stack((sensitivity - W @ D.T,
                                           (W @ vectors) * np.sqrt(np.maximum(eig, 0))))
        # e' (R + SS')^-1 e = min_b ||L^-1(e - Sb)||² + ||b||², R = LL'.
        # Include shared parameter error across runs without forming dense
        # covariance in the number of held-out observations.
        y = _whiten(np.array([r["error"] for r in check]), check, blocks[True])
        A = _whiten(propagated, check, blocks[True])
        b = np.linalg.lstsq(np.vstack((A, np.eye(A.shape[1]))),
                            np.r_[y, np.zeros(A.shape[1])], rcond=None)[0]
        residual = y - A @ b
        holdout_chi_square = float(residual @ residual + b @ b)
        for row, sd, combined in zip(check, np.linalg.norm(sensitivity, axis=1),
                                      np.linalg.norm(propagated, axis=1)):
            total = float(np.hypot(combined, row["sigma"]))
            row.update(parameter_std=float(sd), prediction_std=total,
                       prediction_z=row["error"]/total)
    if profiles:
        # Refit all other parameters independently from the same optimum.
        # Only training residuals enter the objective, including shared noise.
        diagnostics["profiles"] = {}
        for name, candidates in profiles.items():
            j = names.index(name)
            free = np.arange(len(names)) != j
            rows = []
            for value in candidates:
                point = fit.x.copy()
                point[j] = ((value-start[j])/step[j] if linear[j]
                            else ratio(value)-ratio(start[j]) if poisson[j]
                            else np.log(value)-np.log(start[j]))

                def embed(other):
                    z = point.copy()
                    z[free] = other
                    return z

                trial = dict(value=value)
                try:
                    evaluations = 1
                    if free.any():
                        def refit(seed):
                            result = least_squares(lambda other: residuals(embed(other)),
                                                   seed, jac="3-point")
                            if not result.success or not np.isfinite(result.cost):
                                raise ValueError(result.message)
                            return result

                        try:
                            profile = refit(point[free])
                        except (ValueError, ArithmeticError, RuntimeError) as first:
                            # A rank-deficient fit can drift far along a flat
                            # direction. Fixing one coordinate breaks that
                            # cancellation and may invalidate the warm start.
                            if full or not point[free].any():
                                raise
                            trial.update(retry_from_initial=True, warm_start_error=str(first))
                            profile = refit(np.zeros_like(point[free]))
                        point[free] = profile.x
                        evaluations = profile.nfev
                    errors = residuals(point)
                    chi = float(errors @ errors)
                    if not np.isfinite(chi):
                        raise ValueError("nonfinite profile score, check trial scale")
                    trial.update(status="solved", estimates=decode(point).tolist(),
                                 chi_square=chi, delta_chi_square=chi-float(fit.fun @ fit.fun),
                                 evaluations=evaluations)
                except (ValueError, ArithmeticError, RuntimeError) as exc:
                    trial.update(status="unresolved", reason=str(exc))
                rows.append(trial)
            diagnostics["profiles"][name] = rows
    return dict(source=source, parameters=names, units=[roles[k][1] for k in names],
                initial=start.tolist(), estimates=params.tolist(), std=std, covariance=covariance,
                rank=rank, locally_identifiable=full, rank_rtol=rank_rtol, rank_atol=rank_atol,
                singular_values=s.tolist(), condition=condition, evaluations=fit.nfev,
                termination=fit.message, chi_square=float(fit.fun @ fit.fun),
                holdout_chi_square=holdout_chi_square,
                degrees_of_freedom=len(train)-rank, training=train, holdout=check, **attempts, **diagnostics)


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
