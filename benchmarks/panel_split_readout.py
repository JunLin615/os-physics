"""Resolve the offset ambiguity when both contact hypotheses share a power split."""
import argparse
from fractions import Fraction as F
import json

from os_physics.panel_partition import _range
from .panel_many import optimize


def shared(tables, observations, allowance, bias=.0005, offset_error=None):
    """Exact LP for one split, two thermometer offsets and a differential offset limit."""
    if len(tables) != 2 or not all(tables) or not observations:
        raise ValueError("two nonempty hypothesis groups and readings required")
    limit, error = F(bias), F(allowance)
    if min(limit, error) < 0 or (offset_error is not None and F(offset_error) < 0):
        raise ValueError("check allowances")
    # x=bead, y=rejected, two offsets, spare fixed coordinate and objective.
    rows = [([-1, 0, 0, 0, 0, 0], 0), ([0, -1, 0, 0, 0, 0], 0),
            ([1, 1, 0, 0, 0, 0], 1)]
    for sign in (-1, 1):
        rows.extend([([0, 0, sign, 0, 0, 0], limit), ([0, 0, 0, sign, 0, 0], limit),
                     ([0, 0, 0, 0, sign, 0], 0)])
        if offset_error is None:
            rows.append(([0, 0, sign, -sign, 0, -1], 0))
        else:
            rows.append(([0, 0, sign, -sign, 0, 0], 2*F(offset_error)))
    for i, group in enumerate(tables):
        for table in group:
            for k, v in observations.items():
                a, b, c = map(F, table[k])
                for s in (-1, 1):
                    coeff = [s*(b-a), s*(c-a), s*(1-i), s*i, 0, 0]
                    if offset_error is None:
                        rhs = s*(F(v)-a)+error
                    else:
                        coeff[-1] = -1
                        rhs = s*(F(v)-a)
                    rows.append((coeff, rhs))
    answer = optimize(rows, 256)
    if answer is None:
        return dict(unresolved="no certified optimal basis")
    x, y, b, c, _, objective = answer
    result = dict(solid_bead_rejected=list(map(str, [1-x-y, x, y])),
                  offsets_K=list(map(str, [b, c])))
    if offset_error is None:
        return dict(result, minimum_bias_difference_K=_range([objective]),
                    minimum_offset_allowance_K=_range([objective/2]))
    return dict(result, offset_allowance_K=offset_error, minimum_reading_allowance_K=_range([objective]),
                exceeds_allowance=objective > error)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", help="panel_common_calibration output")
    p.add_argument("--offset", nargs="+", type=float, default=[0., .00001, .00005])
    args = p.parse_args()
    with open(args.record, encoding="utf8") as f:
        cal = json.load(f)
    for offset_error in [None, *args.offset]:
        print(json.dumps(shared(cal["tables_K"], cal["observations_K"], cal["allowance_K"], offset_error=offset_error),
                         allow_nan=False))
