"""Find a common readout witness using all supplied times in one experiment."""
import argparse
from fractions import Fraction as F
from itertools import combinations, product, islice
import json

import numpy as np
from scipy.optimize import linprog

from os_physics.panel_partition import _numbers, _range


def linear(matrix, rhs):
    """Small square system with exact coefficients, or None if singular."""
    rows = [list(map(F, r))+[F(v)] for r, v in zip(matrix, rhs, strict=True)]
    for j in range(len(rows)):
        k = next((k for k in range(j, len(rows)) if rows[k][j]), None)
        if k is None:
            return None
        rows[j], rows[k] = rows[k], rows[j]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for k, r in enumerate(rows):
            if j != k and r[j]:
                rows[k] = [x-r[j]*v for x, v in zip(r, rows[j])]
    return [r[-1] for r in rows]


def dot(a, b):
    return sum(i*j for i, j in zip(a, b, strict=True))


def optimize(rows, budget, *, with_dual=False):
    """Use HiGHS only to suggest a basis. Require primal and dual feasibility."""
    matrix, rhs = zip(*rows)
    n = len(matrix[0])
    objective = [0]*(n-1)+[1]
    lp = linprog(objective, np.array(matrix, float), np.array(rhs, float),
                 bounds=(None, None), options=dict(primal_feasibility_tolerance=1.e-9,
                                                   dual_feasibility_tolerance=1.e-9))
    if not lp.success:
        return None
    active = sorted(np.flatnonzero(lp.slack <= 1.e-8),
                    key=lambda k: lp.ineqlin.marginals[k])
    # Ties at fixed bounds or duplicate readings can leave many
    # dependent active rows. Put a maximal independent subset first.
    chosen, pivots = [], []
    for i in active:
        row = list(map(F, matrix[i]))
        for k, v in pivots:
            row = [a-row[k]*b for a, b in zip(row, v)]
        k = next((j for j, x in enumerate(row) if x), None)
        if k is not None:
            chosen.append(i)
            pivots.append((k, [x/row[k] for x in row]))
        if len(chosen) == n:
            break
    active = chosen+[i for i in active if i not in chosen]
    for ids in islice(combinations(active, n), budget):
        a = [matrix[i] for i in ids]
        dual = linear(zip(*a), [0]*(n-1)+[-1])
        if dual is None or min(dual) < 0:
            continue
        x = linear(a, [rhs[i] for i in ids])
        if all(dot(r, x) <= v for r, v in rows):
            if with_dual:
                return x, {int(i): weight for i, weight in zip(ids, dual) if weight}
            return x
    return None


def check(left, right, i, j, relative, allowance, budget=128):
    """Gains before and after for each model, bias difference and objective."""
    rel, error = F(relative), F(allowance)
    if not 0 <= rel <= 1 or error < 0 or type(budget) is not int or budget <= 0:
        raise ValueError("check relative power, allowance and basis budget")
    l, h = map(F, left["bias_K"])
    m, n = map(F, right["bias_K"])
    if l > h or m > n:
        raise ValueError("ordered bias bounds required")
    bounds = [(1-rel, 1+rel)]*4+[(l-n, h-m), (0, 2*rel)]
    box = []
    for k, (lo, hi) in enumerate(bounds):
        for sign, v in ((1, hi), (-1, -lo)):
            box.append(([sign*int(q == k) for q in range(6)], v))
    readings = []
    for row in zip(left["step_K"], left["delayed_K"][i], right["step_K"],
                   right["delayed_K"][j], strict=True):
        a, b, c, d = map(F, row)
        readings.append([a-b, b, d-c, -d, 1])
    if not readings:
        raise ValueError("expected at least one reading")
    signed = [[s*v for v in r] for r in readings for s in (-1, 1)]
    jumps = [([s, -s, 0, 0, 0, -1], 0) for s in (-1, 1)]
    jumps += [([0, 0, s, -s, 0, -1], 0) for s in (-1, 1)]
    result = optimize(box+jumps+[(r+[0], 2*error) for r in signed], budget)
    if result is None:
        # Give both gains the entire box and minimize the largest mismatch.
        # The final variable now denotes a temperature, not the jump cap.
        phase = optimize(box[:-2]+[(r+[-1], 0) for r in signed], budget)
        if phase is not None and phase[-1] > 2*error:
            return dict(separate=True, minimum_gap_K=_range([phase[-1]-2*error]))
        return dict(unresolved="no exact optimal basis recovered")
    a, b, c, d, z, limit = result
    right_bias = max(m, l-z)
    witness = dict(gains=[a, b, c, d], bias_K=[right_bias+z, right_bias],
                   difference_K=[dot(r, result[:5]) for r in readings])
    return dict(separate=False, first_overlap=_range([limit]),
                rational={k: list(map(str, v)) for k, v in witness.items()})


def study(data):
    models = data["models"]
    if len(models) < 2 or not data["jump_s"] or type(data["shared_time"]) is not bool:
        raise ValueError("need competing hypotheses and jump times")
    times = _numbers(data["times_s"], len(data["times_s"]))
    jumps = _numbers(data["jump_s"], len(data["jump_s"]))
    if not times or times[0] <= 0 or tuple(sorted(set(times))) != times or min(jumps) < 0:
        raise ValueError("use increasing positive readings and nonnegative jumps")
    for model in models.values():
        known = dict(zip(times, _numbers(model["step_K"], len(times))))
        for j, row in zip(jumps, model["delayed_K"], strict=True):
            for t, v in zip(times, _numbers(row, len(times))):
                if (t <= j and v) or (t > j and known.setdefault(t-j, v) != v):
                    raise ValueError("inconsistent causal response")
    ids = range(len(jumps))
    for x, y in combinations(models, 2):
        for i, j in (zip(ids, ids) if data["shared_time"] else product(ids, repeat=2)):
            yield dict(models=[x, y], indices=[i, j], **check(
                models[x], models[y], i, j, data["relative"], data["allowance_K"]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file")
    with open(p.parse_args().file, encoding="utf8") as stream:
        data = json.load(stream)
    for row in study(data.get("design", data)):
        print(json.dumps(row, allow_nan=False), flush=True)
