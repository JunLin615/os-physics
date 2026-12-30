"""Fixed-motion local heat sensitivity to representative time errors."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_partner_conserved import _integers
from .shoe_partner_contrast import compare
from .shoe_partner_local_history import responses
from .shoe_partner_rebalance import weighted_snapshots


def derivative(state):
    """Lipschitz constants per unit step fraction and unit nodal energy."""
    z, surface, modal = state
    u, s = _integers(surface)
    m, t = _integers(modal)
    a, d = _integers(z)
    if max(a) >= d:
        raise ValueError("scaled growth must be below one")
    # For relative age in [0,1], exp(z*age) <= 1/(1-max(0,z)).
    gain = abs(m*a) @ abs(u.T)
    return np.array([Q(max(row), s*t*(d-max(0, max(a)))) for row in gain],
                    dtype=object).reshape(-1, 5)


def budget(bank, records, capture):
    """One contact step per leg. Each body may deposit on any surface node."""
    mass = [Q() for _ in bank]
    distance = mass.copy()
    for r, pulse in zip(records, capture, strict=True):
        i = pulse["step"]
        if pulse["steps"] != len(bank) or not 0 <= i < len(bank) or r["source_bin"] != i:
            raise ValueError("one source and contact step per leg required")
        x = Q(pulse["offset_s"])/Q(pulse["step_s"])
        a, b = map(Q, r["fraction"])
        lo, hi = [a+(b-a)*Q(v) for v in pulse["direction"]["time"]]
        energy = Q(r["shoe_J"])+Q(r["platen_J"])
        if not (0 <= lo <= hi <= 1 and 0 <= x <= 1 and min(r["shoe_J"], r["platen_J"]) >= 0):
            raise ValueError("outside step or negative deposit")
        mass[i] += energy*max(abs(x-lo), abs(x-hi))
        distance[i] += energy*max(0, lo-x, x-hi)
    totals = np.full((2, len(bank), 5), Q(), dtype=object)
    for i, (state,) in enumerate(bank):
        gain = derivative(state)
        if gain.shape != totals[0, i:].shape:
            raise ValueError("expected five outputs per remaining leg")
        for dest, error in zip(totals, (mass[i], distance[i])):
            dest[i:] += error*gain
    return {key: dict(local_upper_K=[[_round(x) for x in row[:4]] for row in table],
                      storage_upper_J=[_round(x) for x in table[:, 4]])
            for key, table in zip(("any", "nearest"), totals)}


def study(reference, trial, before, after):
    check = compare(reference, trial)
    if (not reference["inputs"].get("insulated") or not trial["inputs"].get("insulated")
            or reference["inputs"].get("midpoint") or not trial["inputs"].get("midpoint")):
        raise ValueError("compare insulated direction times with insulated midpoints")
    settings = dict(reference["inputs"])
    for name in ("insulated", "segment_pulses"):
        del settings[name]
    if (settings["depth"] != [2, 2] or settings["plane"] != 1 or settings["plate_plane"] != 1
            or not settings["consistent"] or settings["bins"] != 2 or len(check["legs"]) != 4
            or settings.get("contact_steps", 1) != 1):
        raise ValueError("use the coarse four-leg consistent comparison")
    result = {}
    for key, report, motion in (("direction", reference, before), ("midpoint", trial, after)):
        capture = replay(report, motion)
        records = report["history"][-1]["capacity_audit"]["records"]
        result[key] = budget(responses(motion, 2, 1, 1, conserved=True), records, capture)
    frozen = weighted_snapshots(before, settings, segment_pulses=True,
                                insulated=True, midpoint=True)[-1]["pulse_history"]
    keys = ("shoe_mean_K", "shoe_change_y_K", "platen_mean_K", "platen_change_y_K")
    rows = zip(reference["history"][-1]["pulse_history"], frozen,
               trial["history"][-1]["pulse_history"], strict=True)
    result["changes"] = [{k: dict(fixed_K=Q(b[k])-Q(a[k]), feedback_K=Q(c[k])-Q(b[k]),
                                  final_K=Q(c[k])-Q(a[k])) for k in keys} for a, b, c in rows]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "trial", "before", "after"):
        parser.add_argument(name, type=Path)
    print(json.dumps(study(**{k: loads(p.read_text(encoding="utf8"))
                              for k, p in vars(parser.parse_args()).items()}),
                     default=float, allow_nan=False))
