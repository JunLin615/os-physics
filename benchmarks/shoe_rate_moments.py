"""Can the same bounded slip rate supply the recorded pulse time and position?"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

from os_physics.project import loads
from .shoe_centroid_meter import conditioned
from .shoe_deposit_moments import moments, replay
from .shoe_joint_hull import _controls, _moments, _rounding, excluded
from .shoe_partner_common_heat import stripes
from .shoe_partner_contrast import compare


def envelope(chord, work, profile, denominator):
    """Moments of lower and upper densities for normalized work divided by D."""
    a, b = map(Q, chord["cap_Pa"])
    start, end = map(Q, chord["interval"])
    k = Q(chord["stiffness_Pa_m"])
    d, D = denominator
    if not (0 < d <= D and 0 < work[0] <= work[1]):
        raise ValueError("positive ordered denominator and work bounds required")
    base = a+(b-a)*start
    slope = (b-a)*(end-start)
    lower, upper = [Q()]*4, [Q()]*4
    for l, r, low, high in profile:
        x, y = [(v-start)/(end-start) for v in (l, r)]
        for j in range(4):
            mass = (base*(y**(j+1)-x**(j+1))/(j+1)
                    + slope*(y**(j+2)-x**(j+2))/(j+2))*(end-start)/k
            lower[j] += mass*low/(D*work[1])
            upper[j] += mass*high/(d*work[0])
    return lower, upper


def classify(columns, times, positions, band, error=Q()):
    if times[0] > times[1]:
        return "time"
    targets = [(t, y, z, Q(1)) for t, y, z in product(times, *positions)]
    candidates = _moments(columns, targets)
    if candidates is None:
        return "rank_deficient"
    if excluded(candidates):
        return "moment"
    if error:
        # The perturbed moments must pass the preceding test themselves.
        # Allow independent perturbations when testing the reference envelopes.
        # Only single moments and adjacent differences enter excluded().
        # Opposite alternating signs attain all their separate extremes.
        candidates = [(a+e, b-e, c+e, d-e)
                      for a, b, c, d in candidates for e in (-error, error)]
    low, high = band
    above = [tuple(x-y for x, y in zip(row, low)) for row in candidates]
    below = [tuple(x-y for x, y in zip(high, row)) for row in candidates]
    if excluded(above) or excluded(below):
        return "rate"
    return "unresolved"


def check(row, area, pulse, *, rounded_shear=False, cells=None):
    nodes = ((0., 0.), (.01, 0.), (0., .01), (.01, .01))
    a, b = map(Q, row["fraction"])
    columns = _controls(pulse["bary"], [nodes[i] for i in row["nodes"]], (a, b))
    weights = [c[3] for c in columns]
    if rounded_shear:
        from .shoe_stress_moments import conditioned as perturbed
        status, data = perturbed(row, area, weights, cells)
        start, end = Q(), Q(1)
    else:
        status, data = conditioned(row, area)
        start, end = map(Q, pulse["direction"]["time"])
    if data is None:
        return dict(exact=status, rounded=status, free_offset=status)
    (left, right), work, profile = data[:3]
    error = data[3] if rounded_shear else Q()
    band = envelope(row["chord"], work, profile, (min(weights), max(weights)))
    dt = Q(pulse["step_s"])
    result = {}
    for label, cell in (("exact", lambda x: (Q(x), Q(x))), ("rounded", _rounding)):
        lo, hi = [(x/dt-a)/(b-a) for x in cell(pulse["offset_s"])]
        times = max(lo, left, start), min(hi, right, end)
        positions = list(map(cell, pulse["platen_yz_m"]))
        result[label] = classify(columns, times, positions, band, error)
    result["free_offset"] = classify(columns, (max(left, start), min(right, end)),
                                     list(map(_rounding, pulse["platen_yz_m"])), band, error)
    return result


def audit(report, motion, rounded_shear=False, inherit=False):
    return _evaluate(report, motion, replay(report, motion), rounded_shear, inherit)


def _evaluate(report, motion, capture, rounded_shear=False, inherit=False):
    settings = report["inputs"]
    if len(motion) != 5 or settings["bins"] != 2 or settings.get("contact_steps", 1) != 1:
        raise ValueError("one contact step per leg on four legs required")
    yz = np.asarray(motion[0]["yz_m"])
    areas = {tuple(N @ yz[face]): float(area) for face, N, area in
             stripes(motion[0], settings["strip_order"], settings["cuts_m"])}
    records = report["history"][-1]["capacity_audit"]["records"]
    _, original = moments(records, capture, 4)
    extra = {}
    if inherit:
        from .shoe_inherited import key, links
        if settings["strip_order"] != 2 or settings["cuts_m"] != [1e-5, 2e-5, 3e-5]:
            raise ValueError("expected order-two default strips")
        lookup, extra["inheritance"] = links(motion)
    rows = []
    for row, pulse in zip(records, capture, strict=True):
        if pulse["steps"] != 4 or row["source_bin"] != pulse["step"]:
            raise ValueError("mismatched source step")
        area = areas[tuple(row["shoe_yz_m"])]
        cells = None
        detail = dict(piece=row["piece"])
        if inherit:
            index = key(row["shoe_yz_m"], row["source_bin"], row["nodes"], row["chord"])
            matches = lookup.get(index, [])
            if len(matches) != 1:
                raise ValueError("ambiguous stroke assignment")
            link, cells = matches[0]
            detail.update(shoe_yz_m=row["shoe_yz_m"], link=link)
            if cells is None:
                flags = dict.fromkeys(("exact", "rounded", "free_offset"), "chain_"+link["status"])
                rows.append(dict(**detail, **flags))
                continue
        result = check(row, area, pulse, rounded_shear=rounded_shear or inherit, cells=cells)
        rows.append(dict(**detail, **result))
    return dict(**extra, original=original, records=rows, pair_exceeded=report["history"][-1]["pair_exceeded"],
                **{name: Counter(r[name] for r in rows) for name in ("exact", "rounded", "free_offset")})


def study(reference, trial, before, after, *, rounded_shear=False, inherit=False):
    compare(reference, trial)
    return dict(reference=audit(reference, before, rounded_shear, inherit),
                trial=audit(trial, after, rounded_shear, inherit))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--rounded-shear", action="store_true")
    parser.add_argument("--inherit", action="store_true")
    args = vars(parser.parse_args())
    inherit = args.pop("inherit")
    rounded = args.pop("rounded_shear")
    print(json.dumps(study(**{k: loads(p.read_text()) for k, p in args.items()},
                           rounded_shear=rounded, inherit=inherit),
                     allow_nan=False))
