"""Whole bulk stiffness defect, including entries absent in both replays."""
import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import inf, nextafter
from pathlib import Path

from benchmarks.replay_stiffness import capture, exact
from os_physics.project import loads
from os_physics.study import read


def upward(q):
    x = float(q)
    return nextafter(x, inf) if Q(x) < q else x


def archived_displacement(model, state):
    """Check frame-independent indexing against saved deformed vertices and edge IDs."""
    from itertools import combinations
    nodes = model["nodes"]
    u = state["displacement_m"]
    edges = state.get("mid_edges", [])
    mid = state.get("mid_displacement_m", [])
    if (len(u) != len(nodes) or len(mid) != len(edges)
            or any(len(v) != 3 for v in u+mid)
            or state["dofs"] != 3*(len(nodes)+len(edges))
            or [[x+d for x, d in zip(p, v)] for p, v in zip(nodes, u)] != state["deformed_m"]):
        raise ValueError("incompatible archived vertices or degrees of freedom")
    for dofs, _ in model["cells"]:
        vertices = [i//3 for i in dofs[:12:3]]
        if len(dofs) == 30:
            expected = [sorted(pair) for pair in combinations(vertices, 2)]
            indices = [i//3-len(nodes) for i in dofs[12::3]]
            if (any(not 0 <= i < len(edges) for i in indices)
                    or [sorted(edges[i]) for i in indices] != expected):
                raise ValueError("incompatible midpoint order")
        elif edges:
            raise ValueError("unexpected archived midpoints")
    return [Q(x) for row in u+mid for x in row]


def audit(a, b, state=None):
    for key in ("analysis", "nodes", "cells", "calls"):
        if a[key] != b[key]:
            return dict(unresolved="mismatch in "+key)
    old, new = ({(i, j): Q(v) for i, j, v in r["entries"]} for r in (a, b))
    entries = set(old) | set(new)
    for dofs, _ in a["cells"]:
        entries.update(product(dofs, repeat=2))
    truth = exact(a, sorted(entries))
    groups = dict(omitted=[], support=[], equal=[], changed=[])
    for key in truth:
        if key not in old and key not in new:
            groups["omitted"].append(key)
        elif key not in old or key not in new:
            groups["support"].append(key)
        elif old[key] == new[key]:
            groups["equal"].append(key)
        else:
            groups["changed"].append(key)

    displacement = archived_displacement(a, state) if state is not None else None

    def summary(keys):
        def defect(matrix):
            rows, forces = {}, {}
            for i, j in keys:
                delta = matrix.get((i, j), 0)-truth[i, j]
                if displacement is not None:
                    forces[i] = forces.get(i, 0)+delta*displacement[j]
                error = abs(delta)
                rows[i] = rows.get(i, 0)+error
            peak = max(rows.values(), default=Q(0))
            action = {}
            if displacement is not None:
                work = sum(displacement[i]*v for i, v in forces.items())
                action = dict(force_error_upper_N=upward(max(map(abs, forces.values()), default=Q(0))),
                              signed_quadratic_error_J=float(work/2))
            return dict(**action, row_sum_upper_N_m=upward(peak),
                        worst_dof=next((i for i in rows if rows[i] == peak), None) if peak else None)
        return dict(entries=len(keys), exact_nonzero=sum(bool(truth[k]) for k in keys),
                    stored=defect(old), current=defect(new))

    return dict(analysis=a["analysis"], all_entries=summary(truth),
                groups={k: summary(v) for k, v in groups.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("--state", help="path relative to archived fields")
    args = parser.parse_args()
    project = loads(args.project.read_text())
    state = read(project["fields"], args.state) if args.state is not None else None
    print(json.dumps(audit(loads(args.reference.read_text()), capture(project), state),
                     allow_nan=False))
