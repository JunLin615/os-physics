"""Seek common temperatures for two nominal contact hypotheses on one grid."""
import argparse
from fractions import Fraction as F
from itertools import permutations
import json

from os_physics.panel_partition import _range
from .panel_axis_response import coefficients
from .panel_common_calibration import rebuild
from .panel_contour_check import alternate
from .panel_many import dot, optimize
from .panel_transform import invert
from .panel_volume import step


def models(record, both):
    pulse = record["pulse"]
    if len(record["fits"]) != 2:
        raise ValueError("need both hypotheses")
    grids = [dict(q2=fit["q2"], cells=fit["cells"]) if "q2" in fit else
             dict(ny=fit["ny"], nz=fit["nz"]) for fit in record["fits"]]
    if grids[0] != grids[1]:
        raise ValueError("different grids in one comparison")
    if (pulse["off_s"] != record["timestamp_s"] or pulse["jitter_s"] != record["jitter_s"]
            or not 0 <= pulse["jitter_s"] < pulse["off_s"] or not 0 <= pulse["lag_drift_s"]):
        raise ValueError("inconsistent pulse clocks")
    rows = []
    for i, fit in enumerate(record["fits"]):
        sign = 1-2*i
        timing = dict(lag_s=fit["lag_s"]+sign*pulse["lag_drift_s"],
                      cutoff_s=pulse["off_s"]+sign*pulse["jitter_s"], jump_s=(.009, .008)[i])
        lo, hi = min(pulse["jump_s"][i]), max(pulse["jump_s"][i])
        if (not 0 <= lo <= timing["jump_s"] <= hi <= timing["cutoff_s"]
                or abs(F(timing["cutoff_s"])-F(pulse["off_s"])) > F(record["clock_s"])):
            raise ValueError("invalid pulse schedule")
        primary = step if "q2" in fit else invert
        for inverse in ([primary, invert if primary is step else step] if both else [primary]):
            if inverse is primary:
                table = rebuild(fit)
            else:
                columns = [alternate(fit, float(k == 1), float(k == 2)) for k in range(3)]
                table = {k: [c[k] for c in columns] for k in columns[0]}
            terms = list(coefficients(fit, timing, pulse["times_s"], inverse))
            rows.append(dict(hypothesis=i, timing=timing, method=inverse.__name__,
                             table=table, terms=terms))
    return grids[0], rows


def fit_samples(record, rows, times):
    """Minimize the common additive temperature radius with exact shared fractions."""
    p = record["pulse"]
    if (not rows or {r["hypothesis"] for r in rows} != {0, 1} or not record["observations_K"]
            or not times or len(set(times)) != len(times) or not set(times) <= set(p["times_s"])):
        raise ValueError("expected both hypotheses, calibration and distinct recorded times")
    cal, pulse = F(record["allowance_K"]), F(p["allowance_K"])
    rel, cap = F(p["relative"]), F(p["cap"])
    if min(cal, pulse, cap, rel) < 0 or rel >= 1:
        raise ValueError("invalid temperature or gain allowances")
    # Unknowns are bead, rejected, two offsets, four gains and extra K.
    constraints = [([-1]+[0]*8, 0), ([0, -1]+[0]*7, 0), ([1, 1]+[0]*7, 1)]
    for sign in (-1, 1):
        constraints.append(([0, 0, sign, -sign]+[0]*5, 2*F(.00015)))
        for i in range(2):
            for j in (2+i, 4+2*i, 5+2*i):
                v = [0]*9
                v[j] = sign
                constraints.append((v, F(.0005) if j < 4 else sign+rel))
            v = [0]*9
            v[4+2*i:6+2*i] = [sign, -sign]
            constraints.append((v, cap))
    samples = {t: [] for t in times}
    for row in rows:
        i = row["hypothesis"]
        for key, y in record["observations_K"].items():
            a, b, c = map(F, row["table"][key])
            for sign in (-1, 1):
                v = [sign*(b-a), sign*(c-a)]+[0]*6+[-1]
                v[2+i] = sign
                constraints.append((v, cal+sign*(F(y)-a)))
        for t, pair in zip(p["times_s"], row["terms"], strict=True):
            if t in samples:
                v = [0]*8
                v[2+i] = 1
                v[4+2*i:6+2*i] = pair
                samples[t].append(v)
    pulse_rows = {}
    for t, vectors in samples.items():
        for l, r in permutations(range(len(vectors)), 2):
            left, right = vectors[l], vectors[r]
            pulse_rows[len(constraints)] = (t, l, r)
            constraints.append(([a-b for a, b in zip(left, right)]+[-2], 2*pulse))
    # Express temperature rows and temperature variables in microkelvin.
    # HiGHS only proposes a basis. Keep exact represented coefficients.
    unit = 10**6
    scale = [1, 1, unit, unit, 1, 1, 1, 1, unit]
    scaled, multipliers = [], []
    for v, rhs in constraints:
        m = unit if v[2] or v[3] or v[-1] else 1
        multipliers.append(F(m, unit))
        scaled.append(([F(a)*m/k for a, k in zip(v, scale)], F(rhs)*m))
    solution = optimize(scaled, 128, with_dual=True)
    if solution is None:
        return dict(unresolved="no verified optimum")
    scaled_x, weights = solution
    x = [a/k for a, k in zip(scaled_x, scale)]
    if any(dot(v, x) > rhs for v, rhs in constraints):
        raise ArithmeticError("invalid unscaled witness")
    weights = {k: w*multipliers[k] for k, w in weights.items()}
    if (sum(w*constraints[k][1] for k, w in weights.items()) != -x[-1]
            or any(sum(w*constraints[k][0][j] for k, w in weights.items()) != -int(j == 8)
                   for j in range(9))):
        raise ArithmeticError("invalid unscaled dual")
    result = dict(extra_K=_range([x[-1]]), common=x[-1] <= 0,
                  dual=[(k, str(w)) for k, w in sorted(weights.items())],
                  pulse_support=[(*pulse_rows[k], str(w)) for k, w in sorted(weights.items())
                                 if k in pulse_rows])
    if x[-1] > 0:
        return result
    split = [1-x[0]-x[1], x[0], x[1]]
    offsets = x[2:4]
    calibration = []
    for row in rows:
        i = row["hypothesis"]
        errors = {k: dot(split, map(F, row["table"][k]))+offsets[i]-F(y)
                  for k, y in record["observations_K"].items()}
        if max(map(abs, errors.values())) > cal+x[-1]:
            raise ArithmeticError("invalid calibration witness")
        calibration.append({k: str(v) for k, v in errors.items()})
    readings = []
    for t, vectors in samples.items():
        predictions = [dot(v, x[:-1]) for v in vectors]
        center = (min(predictions)+max(predictions))/2
        if any(abs(y-center) > pulse+x[-1] for y in predictions):
            raise ArithmeticError("invalid pulse witness")
        readings.append(dict(time_s=t, common_K=str(center), predictions_K=list(map(str, predictions))))
    return dict(result, solid_bead_rejected=list(map(str, split)), offsets_K=list(map(str, offsets)),
                common_offset_K=str(sum(offsets)/2), gains=list(map(str, x[4:8])),
                calibration_errors_K=calibration, readings=readings)


def study(record, both=False):
    if "pulse" not in record:
        return dict(unresolved="missing calibrated pulse")
    times = record["pulse"]["times_s"]
    retained = [t for t in times if t not in (.02, .06)]
    triple = [.01, .055, .1]
    if sorted(set(times)) != times or not set(triple+[.02, .06]) <= set(times):
        raise ValueError("missing or repeated pulse samples")
    try:
        grid, rows = models(record, both)
    except ArithmeticError as exc:
        return dict(unresolved=str(exc))
    return dict(grid=grid, models=[{k: row[k] for k in ("hypothesis", "timing", "method")}
                                   for row in rows],
                triple=fit_samples(record, rows, triple), retained=fit_samples(record, rows, retained),
                full=fit_samples(record, rows, times))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="+")
    parser.add_argument("--both", action="store_true", help="require both inverse contours simultaneously")
    args = parser.parse_args()
    for path in args.files:
        with open(path, encoding="utf8") as source:
            print(json.dumps(study(json.load(source), args.both), allow_nan=False), flush=True)
