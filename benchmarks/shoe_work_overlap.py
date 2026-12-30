"""Maximum common deposited energy on paired material-time supports."""
import argparse
from collections import defaultdict, deque
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.project import loads
from .shoe_partner_contrast import compare


def _flow(capacities):
    """Augment on shortest residual paths and check against a cut."""
    residual = defaultdict(dict)
    for (i, j), value in capacities.items():
        residual[i][j] = value
        residual[j][i] = Q()
    total = Q()
    while True:
        previous = {"source": None}
        queue = deque(previous)
        while queue and "sink" not in previous:
            i = queue.popleft()
            for j, value in residual[i].items():
                if value and j not in previous:
                    previous[j] = i
                    queue.append(j)
        if "sink" not in previous:
            break
        path = []
        j = "sink"
        while j != "source":
            i = previous[j]
            path.append((i, j))
            j = i
        amount = min(residual[i][j] for i, j in path)
        total += amount
        for i, j in path:
            residual[i][j] -= amount
            residual[j][i] += amount
    cut = sum(v for (i, j), v in capacities.items() if i in previous and j not in previous)
    if total != cut:
        raise ArithmeticError("cut mismatch")
    return total, residual


def overlap(left, right, *, positive=False, same_nodes=False, edge_limit=None):
    groups = defaultdict(list)
    edges = {}
    totals = [Q(), Q()]
    for side, rows in enumerate((left, right)):
        for r in rows:
            a, b = map(Q, r["fraction"])
            x, y = Q(r["shoe_J"]), Q(r["platen_J"])
            vertex = side, r["piece"]
            key = (vertex, "sink") if side else ("source", vertex)
            if key in edges or not 0 <= a <= b <= 1 or min(x, y) < 0 or x+y <= 0:
                raise ValueError("unique pieces with ordered support and positive heat required")
            edges[key] = x+y
            totals[side] += x+y
            group = r["source_bin"], tuple(r["shoe_yz_m"])
            if not side:
                groups[group].append((vertex, a, b, r["nodes"]))
                continue
            for i, lo, hi, nodes in groups[group]:
                length = min(b, hi)-max(a, lo)
                if length < 0 or (positive and not length) or (same_nodes and nodes != r["nodes"]):
                    continue
                cap = totals[0]+1 if edge_limit is None else Q(edge_limit(i[1], vertex[1]))
                if cap < 0:
                    raise ValueError("nonnegative pair capacity required")
                edges[i, vertex] = cap

    amount, residual = _flow(edges)
    pairs = [dict(reference=i[1], trial=j[1], work_J=residual[j][i])
             for i, j in edges if i != "source" and j != "sink" and residual[j][i]]
    if sum(p["work_J"] for p in pairs) != amount:
        raise ArithmeticError("pair mismatch")
    return dict(common_J=amount, reference_only_J=totals[0]-amount,
                trial_only_J=totals[1]-amount, pairs=pairs)


def study(reference, trial):
    result = compare(reference, trial)
    for label, states in (("seed", (reference["baseline"], trial["baseline"])),
                          ("final", (reference["history"][-1], trial["history"][-1]))):
        records = [s["capacity_audit"]["records"] for s in states]
        if any(len(r) != s["pieces"] for r, s in zip(records, states)):
            raise ValueError("incomplete records")
        result[label+"_overlap"] = dict(closed=overlap(*records),
                                        positive=overlap(*records, positive=True),
                                        same_nodes=overlap(*records, positive=True, same_nodes=True))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("trial", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(loads(args.reference.read_text()), loads(args.trial.read_text())),
                     default=float, allow_nan=False))
