"""Rebuild representative space-time moments on saved rocking paths."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_partner_contrast import compare
from .shoe_partner_rebalance import weighted_snapshots


def replay(report, motion):
    settings = dict(report["inputs"])
    options = {key: settings.pop(key) for key in
               ("segment_pulses", "insulated", "midpoint", "contact_steps") if key in settings}
    capture = []
    result = weighted_snapshots(motion, settings, **options, capacity_audit=True,
                                deposit_capture=capture)[-1]
    last = report["history"][-1]
    if any(last[key] != result[key] for key in ("capacity_audit", "pulse_history", "work_J")):
        raise ValueError("saved final work, capacity audit or pulse history differs")
    return capture


def moments(records, capture, legs):
    groups = defaultdict(lambda: [Q() for _ in range(4)])
    outside, over, no_float = [], [], []
    worst = lost = Q()
    low = high = Q()
    for row, pulse in zip(records, capture, strict=True):
        energy = Q(row["shoe_J"])+Q(row["platen_J"])
        when = pulse["step"]*Q(pulse["step_s"])+Q(pulse["offset_s"])
        y, z = map(Q, pulse["platen_yz_m"])
        key = row["source_bin"], tuple(row["shoe_yz_m"])
        values = groups[key]
        for j, x in enumerate((1, when, y, z)):
            values[j] += energy*x
        stride, remainder = divmod(pulse["steps"], legs)
        if remainder or not stride or not 0 <= pulse["step"] < pulse["steps"]:
            raise ValueError("contact steps must tile the motion")
        t = (pulse["step"] % stride + Q(pulse["offset_s"])/Q(pulse["step_s"]))/stride
        a, b = map(Q, row["fraction"])
        start, stop = (a+(b-a)*Q(x) for x in pulse["direction"]["time"])
        dt = Q(pulse["step_s"])
        local = pulse["step"] % stride
        lo = (start*stride-local)*dt
        hi = (stop*stride-local)*dt
        if not 0 <= start <= stop <= 1:
            raise ValueError("invalid direction interval")
        if _round(max(0, lo)) > _round(min(dt, hi), -1):
            no_float.append(row["piece"])
        offset = Q(pulse["offset_s"])
        low += energy*(offset-hi)
        high += energy*(offset-lo)
        if not start <= t <= stop:
            distance = max(lo-offset, offset-hi)
            worst = max(worst, distance)
            lost += energy*distance
            outside.append(row["piece"])
        if row["full_over"]:
            over.append(row["piece"])
    return groups, dict(outside_time=outside, full_over=over, no_float_offset=no_float,
                        max_distance_s=_round(worst), sum_distance_J_s=_round(lost),
                        time_defect_J_s=[_round(low, -1), _round(high)],
                        outside_and_over=sorted(set(over).intersection(outside)))


def contrast(left, right):
    rows = []
    total = [Q()]*4
    absolute = [Q()]*4
    labels = ("heat_J", "time_J_s", "platen_y_J_m", "platen_z_J_m")
    for key in sorted(left.keys() | right.keys()):
        a, b = (side.get(key, [Q()]*4) for side in (left, right))
        delta = [y-x for x, y in zip(a, b, strict=True)]
        for j, d in enumerate(delta):
            total[j] += d
            absolute[j] += abs(d)
        rows.append(dict(source_bin=key[0], shoe_yz_m=key[1], **dict(zip(labels, delta))))
    return dict(delta=dict(zip(labels, total)), sum_abs_group=dict(zip(labels, absolute)), groups=rows)


def study(reference, trial, before, after):
    check = compare(reference, trial)
    groups = []
    result = {}
    for label, report, motion in (("reference", reference, before), ("trial", trial, after)):
        capture = replay(report, motion)
        records = report["history"][-1]["capacity_audit"]["records"]
        group, flags = moments(records, capture, len(check["legs"]))
        result[label] = dict(capture=capture, **flags)
        groups.append(group)
    return dict(**result, **contrast(*groups))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text(encoding="utf8"))
                              for k, p in vars(parser.parse_args()).items()}),
                     default=float, allow_nan=False))
