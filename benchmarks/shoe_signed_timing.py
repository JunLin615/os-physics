"""Signed time sensitivity for each stored source vector and its own age range."""
import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from os_physics.monitor_bracket import _round
from os_physics.project import loads
from .shoe_deposit_moments import replay
from .shoe_partner_conserved import _integers
from .shoe_partner_face import hat
from .shoe_partner_local_history import responses
from .shoe_timing_budget import budget
from .shoe_partner_rebalance import weighted_snapshots


_SCALE = 1 << 224


def decay(x):
    """Bracket exp(-x) by 96 squarings of 1-y and 1/(1+y), y=x/2^96."""
    x = Q(x)
    if x < 0:
        raise ValueError("nonnegative decay required")
    if x >= 224:
        return 0, 1
    y = x/(1 << 96)
    lo = int((1-y)*_SCALE)
    hi = -int((-_SCALE)//(1+y))
    for _ in range(96):
        lo = lo*lo//_SCALE
        hi = -((-hi*hi)//_SCALE)
    return lo, hi


def signed(state, source, offset, interval):
    """Enclose output at an allowed time minus output at the stored time."""
    z, surface, modal = state
    a, b = map(Q, interval)
    x = Q(offset)
    if not (0 <= a <= b <= 1 and 0 <= x <= 1) or np.max(z) > 0:
        raise ValueError("nonpositive scaled rates and times in the step required")
    u, U = _integers(surface)
    f, F = _integers(modal)
    q, D = _integers(source)
    rates, R = _integers(-z)
    # d/dx exp(z*(1-x)) = -z exp(z*(1-x)). Combine identical
    # rates exactly before putting independent intervals on exponentials.
    coeff = f*((q @ u)*rates)
    lower = np.zeros(len(f), dtype=object)
    upper = lower.copy()
    for r in set(rates)-{0}:
        c = coeff[:, rates == r].sum(axis=1)
        lo = decay(Q(r, R)*(1-min(x, a)))[0]
        hi = decay(Q(r, R)*(1-max(x, b)))[1]
        lower += np.minimum(c*lo, c*hi)
        upper += np.maximum(c*lo, c*hi)
    scale = U*F*D*R*_SCALE
    result = []
    for lo, hi in zip(lower, upper):
        products = [Q(v, scale)*(t-x) for v in (lo, hi) for t in (a, b)]
        result.append([min(products), max(products)])
    return np.array(result, dtype=object).reshape(-1, 5, 2)


def study(report, motion):
    config = report["inputs"]
    if not (config.get("insulated") and config["consistent"] and config["depth"] == [2, 2]
            and config["plane"] == config["plate_plane"] == 1 and config["bins"] == 2
            and len(motion) == 5 and config.get("contact_steps", 1) == 1):
        raise ValueError("expected the insulated four-leg coarse grid")
    capture = replay(report, motion)
    records = report["history"][-1]["capacity_audit"]["records"]
    bank = responses(motion, 2, 1, 1, conserved=True)
    previous = budget(bank, records, capture)
    total = np.full((len(bank), 5, 2), Q(), dtype=object)
    for row, pulse in zip(records, capture, strict=True):
        step = pulse["step"]
        source = np.r_[row["shoe_J"]*hat(row["shoe_yz_m"], 1),
                       row["platen_J"]*hat(pulse["platen_yz_m"], 1)]
        offset = Q(pulse["offset_s"])/Q(pulse["step_s"])
        a, b = map(Q, row["fraction"])
        target = [a+(b-a)*Q(t) for t in pulse["direction"]["time"]]
        total[step:] += signed(bank[step][0], source, offset, target)
    def outward(pair):
        return [_round(pair[0], -1), _round(pair[1])]
    comparison = {}
    if config.get("midpoint"):
        settings = {k: v for k, v in config.items() if k not in
                    ("insulated", "segment_pulses", "midpoint", "contact_steps")}
        other = weighted_snapshots(motion, settings, insulated=True, segment_pulses=True)[-1]
        names = ("shoe_mean_K", "shoe_change_y_K", "platen_mean_K", "platen_change_y_K")
        changes = [[Q(b[k])-Q(a[k]) for k in names] for a, b in
                   zip(report["history"][-1]["pulse_history"], other["pulse_history"], strict=True)]
        outside = [[i, j] for i, row in enumerate(changes) for j, x in enumerate(row)
                   if not total[i, j, 0] <= x <= total[i, j, 1]]
        comparison = dict(replayed_change_K=[list(map(float, row)) for row in changes],
                          outside=outside)
    return dict(**comparison, normalized_worst_node=previous,
                local_change_K=[[outward(pair) for pair in row[:4]] for row in total],
                storage_change_J=[outward(row[4]) for row in total])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parser.add_argument("motion", type=Path)
    args = parser.parse_args()
    print(json.dumps(study(*(loads(p.read_text(encoding="utf8"))
                             for p in (args.report, args.motion))), allow_nan=False))
