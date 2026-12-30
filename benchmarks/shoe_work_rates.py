"""Limit shared heat by simultaneous rates along two saved material paths."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from os_physics.slip_work import _bounds, _root
from .shoe_partner_contrast import compare
from .shoe_work_overlap import overlap


def profile(row, panels):
    """Linear upper rates in J per leg fraction. Zero panels ignores incoming traction."""
    chord = row["chord"]
    a, b = map(Q, chord["cap_Pa"])
    v = tuple(map(Q, chord["change_Pa"]))
    s = tuple(map(Q, chord["initial_Pa"]))
    k = Q(chord["stiffness_Pa_m"])
    lo, hi = map(Q, chord["interval"])
    x, y = map(Q, row["fraction"])
    work = Q(row["work_J_m2"])
    if (len(v) != 2 or len(s) != 2 or min(a, b) < 0 or k <= 0 or work <= 0
            or not 0 <= x < y <= 1 or not 0 <= lo < hi <= 1
            or type(panels) is not int or panels < 0):
        raise ValueError("expected positive work, stiffness, duration and valid stroke inputs")
    raw = []
    status = "free"
    if panels:
        result = _bounds(s, v, a, b, k, lo, hi, panels, raw)
        if result is None:
            status = "outside_initial_disk"
        else:
            lower, upper = result[0]
            status = "below" if work < lower else "above" if work > upper else "within"
    if status in ("free", "outside_initial_disk"):
        speed = max(Q(), _root(sum(i*i for i in v))[1]-(b-a))
        raw = [(lo, hi, Q(), speed)]
        if not panels and work*k > speed*(hi-lo)*(a+(b-a)*(hi+lo)/2):
            status = "above"

    scale = (Q(row["shoe_J"])+Q(row["platen_J"]))/work/k
    dt = (y-x)/(hi-lo)
    lines = []
    for l, r, _, speed in raw:
        rate = speed*scale/dt
        lines.append((x+(l-lo)*dt, x+(r-lo)*dt,
                      (a+(b-a)*l)*rate, (a+(b-a)*r)*rate))
    return lines, status


def minimum(left, right, start=Q(), stop=Q(1)):
    """Integral of the pointwise minimum of two piecewise affine upper rates."""
    total = Q()
    for a, b, u, v in left:
        for c, d, w, z in right:
            lo, hi = max(a, c, start), min(b, d, stop)
            if hi <= lo:
                continue
            p, q = (u+(v-u)*(t-a)/(b-a) for t in (lo, hi))
            r, s = (w+(z-w)*(t-c)/(d-c) for t in (lo, hi))
            area = min(p, r)+min(q, s)
            if (p-r)*(q-s) < 0:
                # Twice the area between the min and its endpoint chord.
                h, k = abs(p-r), abs(q-s)
                area += h*k/(h+k)
            total += (hi-lo)*area/2
    return total


def limits(left, right, panels, *, same_nodes=False):
    profiles, flags = [], []
    for records in (left, right):
        table, issues = {}, {}
        for row in records:
            key = row["piece"]
            table[key], status = profile(row, panels)
            if status not in ("free", "within"):
                issues.setdefault(status, []).append(key)
        profiles.append(table)
        flags.append(issues)

    def edge(i, j):
        # Round up once per edge to contain denominator growth in the flow.
        return _round(minimum(profiles[0][i], profiles[1][j]))

    result = overlap(left, right, positive=True, same_nodes=same_nodes, edge_limit=edge)
    return dict(**result, reference_flags=flags[0], trial_flags=flags[1])


def study(reference, trial):
    check = compare(reference, trial)
    if len(check["legs"]) != 4 or reference["inputs"].get("contact_steps", 1) != 1:
        raise ValueError("expected one contact step per leg on four legs")
    for name, runs in (("seed", (reference["baseline"], trial["baseline"])),
                       ("final", (reference["history"][-1], trial["history"][-1]))):
        records = [s["capacity_audit"]["records"] for s in runs]
        if any(len(r) != s["pieces"] for r, s in zip(records, runs)):
            raise ValueError("incomplete records")
        base = overlap(*records, positive=True)["common_J"]
        rates = {"positive_J": base}
        for key, panels in (("free", 0), ("incoming", 1), ("refined", 8)):
            result = limits(*records, panels)
            rates[key] = dict(**result, tightening_J=base-result["common_J"])
        check[name+"_rates"] = rates
    return check


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("trial", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(loads(args.reference.read_text()), loads(args.trial.read_text())),
                     default=float, allow_nan=False))
