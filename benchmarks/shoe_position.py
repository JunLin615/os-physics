"""Audit a representative platen y against a joint mean projection."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_joint_moment import chord, project


def stages(row, pulse):
    """Evaluate stored inputs exactly until the final recorded deposit."""
    box = pulse["direction"]
    a, b = map(Q, row["fraction"])
    mean = sum(map(Q, box["time"]))/2
    t = a+(b-a)*mean
    bary = pulse["bary"]
    weights = [Q(c)+t*(Q(l)+t*Q(q)) for c, l, q in bary]
    y = [Q((0., .01, 0., .01)[i]) for i in row["nodes"]]
    center = list(map(Q, box["centre"]))
    clipped = [max(Q(), v) for v in center]
    if min(sum(weights), sum(clipped)) <= 0:
        raise ValueError("positive homogeneous denominator and nonempty center required")

    def dot(vector):
        return sum(v*w for v, w in zip(vector, y, strict=True))

    limits = project(chord(bary, y, (a, b)), (Q(), Q()), box["time"])
    return limits[:2], dict(at_mean=dot(weights)/sum(weights), center=dot(center),
                            clipped=dot(clipped), normalized=dot(clipped)/sum(clipped),
                            stored=Q(pulse["platen_yz_m"][0]))


def audit(records, capture):
    result = dict(no_binary64_y=[], nearest_change_m={})
    for row, pulse in zip(records, capture, strict=True):
        (low, high), values = stages(row, pulse)
        energy = Q(row["shoe_J"])+Q(row["platen_J"])
        first, last = _round(low), _round(high, -1)
        if first > last:
            result["no_binary64_y"].append(row["piece"])
        elif not low <= values["stored"] <= high:
            closest = first if values["stored"] < low else last
            result["nearest_change_m"][row["piece"]] = Q(closest)-values["stored"]
        previous = values["at_mean"]
        for name, y in values.items():
            item = result.setdefault(name, dict(outside=[], max_excess_m=Q(), max_change_m=Q(),
                                               change_J_m=Q(), absolute_change_J_m=Q()))
            excess = max(Q(), low-y, y-high)
            if excess:
                item["outside"].append(row["piece"])
            item["max_excess_m"] = max(item["max_excess_m"], excess)
            item["max_change_m"] = max(item["max_change_m"], abs(y-previous))
            item["change_J_m"] += energy*(y-previous)
            item["absolute_change_J_m"] += energy*abs(y-previous)
            previous = y
    return result


def study(report, motion):
    if report["inputs"]["bins"] != 2 or report["inputs"].get("contact_steps", 1) != 1:
        raise ValueError("expected two bins and one step per leg")
    records = report["history"][-1]["capacity_audit"]["records"]
    return audit(records, replay(report, motion))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("motion", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(loads(args.report.read_text()), loads(args.motion.read_text())),
                     default=float, allow_nan=False))
