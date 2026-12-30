"""Relax a pair of unknown switch times over supplied monotone step bins."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product
import json

from os_physics.panel_partition import _range
from .panel_many import optimize


def relaxation(x, y, i, j, cut, relative, allowance, budget=128, *, cap=None):
    """Lower-bound the Chebyshev mismatch over the entire gain box."""
    rel, error = F(relative), F(allowance)
    if not 0 <= rel <= 1 or error < 0:
        raise ValueError("invalid tolerances")
    limit = 2*rel if cap is None else F(cap)
    if limit < 0:
        raise ValueError("use a nonnegative jump cap")
    l, h = map(F, x["bias_K"])
    m, n = map(F, y["bias_K"])
    if l > h or m > n:
        raise ValueError("check bias limits")
    bounds = [(1-rel, 1+rel)]*4+[(l-n, h-m)]
    box = [([sign*int(q == k) for q in range(6)], bound)
           for k, (a, b) in enumerate(bounds) for sign, bound in ((1, b), (-1, -a))]

    if limit < 2*rel:
        for s in (-1, 1):
            box.extend([([s, -s, 0, 0, 0, 0], limit), ([0, 0, s, -s, 0, 0], limit)])

    def columns(model, index):
        rows = model["delayed_K"]
        for full, high, low, off in zip(model["step_K"], rows[index], rows[index+1],
                                        rows[cut], strict=True):
            if not 0 <= off <= low <= high <= full:
                raise ValueError("need ordered causal step samples")
            yield F(full)-F(off), F(low)-F(off), F(high)-F(off)

    pairs = list(zip(columns(x, i), columns(y, j), strict=True))
    if not pairs:
        raise ValueError("expected readings")
    margins = []
    for sx, sy in product((-1, 1), repeat=2):
        rows = box+[([sx, -sx, 0, 0, 0, 0], 0), ([0, 0, sy, -sy, 0, 0], 0)]
        for (a, lo, hi), (b, left, right) in pairs:
            for sign in (-1, 1):
                # Minimize this signed mismatch separately at every
                # reading, ignoring correlations induced by a common time.
                p = lo if sign*sx > 0 else hi
                q = right if sign*sy > 0 else left
                rows.append(([sign*(a-p), sign*p, sign*(q-b), -sign*q, sign, -1], 0))
        result = optimize(rows, budget)
        if result is None:
            return dict(unresolved="basis recovery failed")
        # The two independently minimized signed residuals can both be
        # negative. The distance between overlapping intervals is zero.
        margins.append(max(F(0), result[-1])-2*error)
    gap = min(margins)
    return dict(relaxed_gap_K=_range([gap]), separated=gap > 0)


def study(data, count, cap=None):
    times = data["jump_s"]
    if (type(count) is not int or count < 2 or len(times) <= count
            or any(not 0 <= a < b for a, b in zip(times[:count-1], times[1:count]))
            or min(times[count:]) < times[count-1]):
        raise ValueError("ordered nonnegative gain changes up to each cutoff required")
    for cut in range(count, len(times)):
        for a, b in combinations(data["models"], 2):
            for i, j in product(range(count-1), repeat=2):
                yield dict(cap=cap, off_s=times[cut], models=[a, b], jump_s=[times[i:i+2], times[j:j+2]],
                           **relaxation(data["models"][a], data["models"][b], i, j, cut,
                                        data["relative"], data["allowance_K"], cap=cap))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", help="output of panel_cooling")
    parser.add_argument("--cap", type=float)
    args = parser.parse_args()
    with open(args.file, encoding="utf8") as stream:
        record = json.load(stream)
    for row in study(record["step_table"], record["gain_changes"], args.cap):
        print(json.dumps(row, allow_nan=False))
