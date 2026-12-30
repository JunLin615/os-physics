"""Shared time and platen position with uncertain Coulomb radii and incoming shear."""
import argparse
from fractions import Fraction as Q
from itertools import pairwise
import json
from pathlib import Path

from os_physics.project import loads
from os_physics.slip_work import _root
from .shoe_disjoint_flow import bounds
from .shoe_joint_hull import _rounding
from .shoe_partner_contrast import compare
from .shoe_work_locations import paths
from .shoe_work_rates import minimum


def envelope(row, *, rounded=True, fixed_caps=False, incoming=None):
    """Bound power per leg fraction using the derivative of stress dot trial."""
    def cell(x):
        return _rounding(x) if rounded else (Q(x), Q(x))

    def nearest(pair):
        return max(Q(), pair[0], -pair[1])

    chord = row["chord"]
    a, b = chord["cap_Pa"]
    s, v = [list(map(cell, chord[key])) for key in ("initial_Pa", "change_Pa")]
    k, work = Q(chord["stiffness_Pa_m"]), Q(row["work_J_m2"])
    lo, hi = map(Q, chord["interval"])
    x, y = map(Q, row["fraction"])
    if (min(a, b) < 0 or len(s) != 2 or len(v) != 2 or min(k, work) <= 0
            or not 0 <= lo < hi <= 1 or not 0 <= x < y <= 1):
        raise ValueError("invalid stroke or work interval")
    if incoming is not None:
        if len(incoming) != 2 or any(not low <= l <= h <= high
                                     for (low, high), (l, h) in zip(s, incoming)):
            raise ValueError("inherited shear outside the recorded cells")
        s = incoming
    al, au = (Q(a), Q(a)) if fixed_caps else cell(a)
    bl, bu = (Q(b), Q(b)) if fixed_caps else cell(b)
    al, bl = max(Q(), al), max(Q(), bl)
    slope = bl-au, bu-al
    speed2 = sum(max(l*l, h*h) for l, h in v)
    speed = max(Q(), _root(speed2)[1]-slope[0])
    # k P <= max(0, F), F = stress dot trial - cap * cap'.
    # In slip z = trial dot normal and -z(z-cap') <= cap'^2/4.
    # Stick has no correction, so F' <= speed2 - 3 cap'^2/4 in both.
    f = sum(max(i*j for i in p for j in q) for p, q in zip(s, v))
    f -= min(al*slope[0], au*slope[0])
    g = speed2-3*nearest(slope)**2/4
    c, d = au*speed, (bu-au)*speed
    excluded = sum(nearest(p)**2 for p in s) > au*au
    if excluded:
        # No consistent incoming shear. Keep a free-direction ceiling
        # separately flagged, without pretending to repair that record.
        f, g = c, d
    cuts = {lo, hi}
    for intercept, gradient in ((f, g), (f-c, g-d)):
        if gradient and lo < -intercept/gradient < hi:
            cuts.add(-intercept/gradient)
    dt = (y-x)/(hi-lo)
    scale = (Q(row["shoe_J"])+Q(row["platen_J"]))/work/k/dt

    def value(t):
        return max(Q(), min(f+g*t, c+d*t))*scale

    return [(x+(l-lo)*dt, x+(r-lo)*dt, value(l), value(r))
            for l, r in pairwise(sorted(cuts))], excluded


def audit(left, right, tolerance, depth, *, rounded=True, offset=0):
    groups = []
    flags = {"excluded_disk": set(), "insufficient_capacity": set()}
    for side, rows in enumerate((left, right)):
        group = []
        for row in rows:
            lines, excluded = envelope(row, rounded=rounded)
            key = side, row["piece"]
            if excluded:
                flags["excluded_disk"].add(key)
            if minimum(lines, lines) < Q(row["shoe_J"])+Q(row["platen_J"]):
                flags["insufficient_capacity"].add(key)
            group.append(dict(row, rate=lines))
        groups.append(group)
    shift, eps = Q(offset), Q(tolerance)
    result = bounds(*groups, eps, depth, markings=flags, y_window=(shift-eps, shift+eps))
    result["flags"] = {k: sorted(ids) for k, ids in flags.items()}
    return result


def study(reference, trial, before, after, *, tolerance_fm=1, depth=6, offset_fm=0):
    compare(reference, trial)
    runs = paths(reference, trial, before, after)
    eps, shift = Q(tolerance_fm, 10**15), Q(offset_fm)/10**15
    return dict(offset_m=str(shift), tolerance_m=str(eps),
                nominal=bounds(*runs, eps, depth, y_window=(shift-eps, shift+eps)),
                exact_inputs=audit(*runs, eps, depth, rounded=False, offset=shift),
                rounded_inputs=audit(*runs, eps, depth, offset=shift))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--tolerance-fm", type=int, default=1)
    parser.add_argument("--depth", type=int, default=6)
    parser.add_argument("--offset-fm", type=Q, default=0)
    args = vars(parser.parse_args())
    inputs = {k: loads(args.pop(k).read_text()) for k in ("reference", "trial", "before", "after")}
    print(json.dumps(study(**inputs, **args), allow_nan=False))
