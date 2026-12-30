"""Require one calibrated heater split per contact hypothesis on both heat grids."""
import argparse
from copy import deepcopy
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range, _vertices
from .panel_common_pulse import common
from .panel_mismatch import _table


def feasible(tables, observed, allowance, *, reserve=None):
    # x=bead, y=rejected. The solid gets 1-x-y. Use the exact same
    # rounded observation intervals as panel_mismatch.compare.
    limits = [(-1, 0, 0, 0), (0, -1, 0, 0), (1, 1, 0, 1)]
    for t in tables:
        for name, v in observed.items():
            a, b, c = map(F, t[name])
            low, high = F(v-allowance), F(v+allowance)
            if reserve is not None:
                radius = F(allowance)-F(reserve)
                low, high = max(low, F(v)-radius), min(high, F(v)+radius)
            limits.extend([(b-a, c-a, 1, high-a), (a-b, a-c, -1, a-low)])
    return _vertices(limits, (-F(.0005), F(.0005)))


def interpolate(vertices, bias):
    """Recover one feasible split at the rational bias by convex interpolation."""
    lo = min(vertices, key=lambda v: v[-1])
    hi = max(vertices, key=lambda v: v[-1])
    if not lo[-1] <= bias <= hi[-1]:
        raise ArithmeticError("bias outside common calibration")
    w = (bias-lo[-1])/(hi[-1]-lo[-1]) if hi[-1] != lo[-1] else F(0)
    return [a+(b-a)*w for a, b in zip(lo[:3], hi[:3])]


def rebuild(fit):
    return _table(fit["ny"], fit["nz"], fit["wire_J_K"], fit["lag_s"],
                  fit["depth_contrast"], tuple(fit["q2"]) if "q2" in fit else None,
                  fit.get("cells", 64))


def study(records, reserve=.00002, jump=.01):
    data = deepcopy(records)
    if any("pulse" not in d for d in data):
        return dict(unresolved="missing pulse")
    y, allowance = data[0]["observations_K"], data[0]["allowance_K"]
    if not 0 <= reserve <= allowance:
        raise ValueError("check calibration reserve")
    if data[1]["observations_K"] != y or data[1]["allowance_K"] != allowance:
        raise ValueError("check calibration records")
    try:
        tables = [[rebuild(d["fits"][i]) for d in data] for i in range(2)]
    except ArithmeticError as exc:
        return dict(unresolved=str(exc))
    identical = feasible(tables[0]+tables[1], y, allowance)
    sets = [feasible(pair, y, allowance, reserve=reserve) for pair in tables]
    result = dict(observations_K=y, allowance_K=allowance, tables_K=tables,
                  identical_split_and_bias_feasible=bool(identical),
                  requested_reserve_K=reserve, vertex_counts=list(map(len, sets)))
    if not all(sets):
        return dict(result, unresolved="no common calibration at requested reserve")
    for i, vertices in enumerate(sets):
        interval = _range([v[-1] for v in vertices])
        for record in data:
            for row in record["pulse"]["endpoints"][i]:
                row["bias_K"] = interval
    hit = common(data, jump)
    result["pulse"] = hit
    if "bias_K" not in hit:
        return result
    splits, errors = [], []
    for pair, vertices, bias in zip(tables, sets, map(F, hit["bias_K"]), strict=True):
        split = interpolate(vertices, bias)
        splits.append(list(map(str, split)))
        for table in pair:
            for name, target in y.items():
                prediction = bias+sum(a*F(b) for a, b in zip(split, table[name], strict=True))
                errors.append(abs(prediction-F(target)))
    margin = F(allowance)-max(errors)
    if margin < F(reserve):
        raise ArithmeticError("reconstructed split violates calibration reserve")
    return dict(result, solid_bead_rejected=splits,
                calibration_reserve_K=_range([margin]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("files", nargs=2)
    p.add_argument("--reserve", type=float, default=.00002)
    p.add_argument("--jump", type=float, default=.01)
    args = p.parse_args()
    records = []
    for file in args.files:
        with open(file, encoding="utf8") as stream:
            records.append(json.load(stream))
    print(json.dumps(study(records, args.reserve, args.jump), allow_nan=False))
