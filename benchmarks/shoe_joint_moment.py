"""Joint signed space-time moments of the stored sliding work."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_deposit_moments import replay, moments
from .shoe_partner_contrast import compare
from .shoe_partner_rebalance import weighted_snapshots
from .shoe_work_domain import overlay


def chord(bary, values, spans):
    """Affine endpoint interpolant plus range of its rational defect."""
    a, b = map(Q, spans)
    if not 0 <= a <= b <= 1:
        raise ValueError("invalid piece support")
    n, d = [Q()]*3, [Q()]*3
    for poly, value in zip(bary, values, strict=True):
        c, l, q = map(Q, poly)
        for i, (x, y) in enumerate(((a, a), (a, b), (b, b))):
            control = c+l*(x+y)/2+q*x*y
            n[i] += Q(value)*control
            d[i] += control
    if min(d) <= 0:
        raise ValueError("positive denominator controls required")
    left, right = n[0]/d[0], n[2]/d[2]
    # Elevate N to degree three and subtract L*D. Divide each
    # control by its corresponding elevated denominator control.
    errors = (Q(), (n[0]+2*n[1]-right*d[0]-2*left*d[1])/(d[0]+2*d[1]),
              (2*n[1]+n[2]-2*right*d[1]-left*d[2])/(2*d[1]+d[2]))
    return left, right, min(errors), max(errors)


def project(line, times, mean):
    """Bound E[y - v*t], given endpoint values of v*t in metres."""
    left, right, low, high = line
    a, b = map(Q, mean)
    if not 0 <= a <= b <= 1:
        raise ValueError("invalid mean")
    start, stop = times
    y = [left+(right-left)*x for x in (a, b)]
    t = [start+(stop-start)*x for x in (a, b)]
    joined = [i-j for i, j in zip(y, t)]
    return (min(joined)+low, max(joined)+high,
            min(y)-max(t)+low, max(y)-min(t)+high)


def audit(records, capture, speed):
    totals = [Q()]*4
    outside = []
    representative = Q()
    for row, pulse in zip(records, capture, strict=True):
        i = pulse["step"]
        if pulse["steps"] != 4 or i != row["source_bin"]:
            raise ValueError("one step per leg required")
        dt = Q(pulse["step_s"])
        origin = Q(row["shoe_yz_m"][0])
        values = [Q((0., .01, 0., .01)[j])-origin for j in row["nodes"]]
        line = chord(pulse["bary"], values, row["fraction"])
        times = [speed*(i+Q(x))*dt for x in row["fraction"]]
        limits = project(line, times, pulse["direction"]["time"])
        energy = Q(row["shoe_J"])+Q(row["platen_J"])
        for j, bound in enumerate(limits):
            totals[j] += energy*bound
        value = Q(pulse["platen_yz_m"][0])-origin-speed*(i*dt+Q(pulse["offset_s"]))
        representative += energy*value
        if not limits[0] <= value <= limits[1]:
            outside.append(row["piece"])
    lo, hi, a, b = totals
    return dict(joint_J_m=[_round(lo, -1), _round(hi)],
                separate_J_m=[_round(a, -1), _round(b)],
                representative_J_m=representative, outside=outside)


def changes(before, after, speed):
    """Symmetric work/centroid decomposition for represented deposits."""
    def mean(key, row):
        heat, time, y, _ = row
        return (y-speed*time)/heat-Q(key[1][0])

    heat = position = unmatched = Q()
    absolute = [Q()]*3
    for key in before.keys() | after.keys():
        a, b = before.get(key), after.get(key)
        if a and b:
            x, y = mean(key, a), mean(key, b)
            work = (b[0]-a[0])*(x+y)/2
            shift = (a[0]+b[0])*(y-x)/2
            heat += work
            position += shift
            absolute[0] += abs(work)
            absolute[1] += abs(shift)
        else:
            value = (1 if b else -1)*(a or b)[0]*mean(key, a or b)
            unmatched += value
            absolute[2] += abs(value)
    return dict(work_J_m=heat, centroid_J_m=position, unmatched_J_m=unmatched,
                total_J_m=heat+position+unmatched, sum_abs_group_J_m=absolute)


def study(reference, trial, before, after):
    check = compare(reference, trial)
    settings = dict(reference["inputs"])
    if (not settings.get("insulated") or not trial["inputs"].get("insulated")
            or settings.get("midpoint") or not trial["inputs"].get("midpoint")
            or settings["bins"] != 2 or len(check["legs"]) != 4
            or settings.get("contact_steps", 1) != 1):
        raise ValueError("expected four insulated legs with direction then midpoint timing")
    runs = [(r["history"][-1]["capacity_audit"]["records"], replay(r, motion))
            for r, motion in ((reference, before), (trial, after))]
    frozen = []
    for key in ("segment_pulses", "insulated", "midpoint", "contact_steps"):
        settings.pop(key, None)
    fixed = weighted_snapshots(before, settings, segment_pulses=True, insulated=True,
                               capacity_audit=True, midpoint=True, deposit_capture=frozen)[-1]
    if fixed["capacity_audit"]["records"] != runs[0][0]:
        raise ValueError("timing switch altered the mechanical work records")
    middle = moments(runs[0][0], frozen, 4)[0]
    (first, flags), (last, end) = [moments(*run, 4) for run in runs]
    results = []
    for speed in map(Q, (-.01, 0., .01)):
        results.append(dict(speed_m_s=speed, direction=audit(*runs[0], speed),
                            midpoint=audit(*runs[1], speed), timing=changes(first, middle, speed),
                            feedback=changes(middle, last, speed), total=changes(first, last, speed)))
    return dict(direction=flags, midpoint=end, projections=results,
                pairing=overlay(runs[0][0], runs[1][0], 4, 2)["counts"],
                reference=check["reference"], trial=check["trial"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text(encoding="utf8"))
                              for k, p in vars(parser.parse_args()).items()}),
                     default=float, allow_nan=False))
