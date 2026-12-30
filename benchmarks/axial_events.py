"""Directional speed at potential contact zeros for any of three guided rods."""
from itertools import product

import numpy as np

from .axial_defect import H, BETA, FMAX


def speed(target, states, force, radius, bath, band, low_tip, high_tip):
    """Rate of free overlap with target excluded, evaluated only at its zeros."""
    others = [i for i in range(3) if i != target]
    options = {"open": (False,), "loaded": (True,), "uncertain": (False, True)}
    lo = np.maximum(0., force.min(axis=0)-radius)
    hi = np.minimum(FMAX, force.max(axis=0)+radius)
    lo[target] = hi[target] = 0.
    # 400 exp(beta F) U' = 400 h (B - exp(beta F) U_tip) / 20000.
    # True U is nonnegative. Preserve both signs for cooling and heating.
    drive = np.array([bath-band-np.exp(BETA*hi)*np.maximum(high_tip, 0.),
                      bath+band-np.exp(BETA*lo)*np.maximum(low_tip, 0.)])
    h = 4000+100*np.array([lo, hi])
    rates = (drive[:, None]*h[None, :]).reshape(4, 3)*.02
    limits = np.column_stack((rates.min(axis=0), rates.max(axis=0)))
    bounds = []
    for mask in product(*(options[states[i]] for i in others)):
        active = [i for i, flag in zip(others, mask) if flag]
        for slopes in product((0., 400*321*BETA), repeat=len(active)):
            row = np.eye(3)[target]
            if active:
                matrix = H[np.ix_(active, active)]-np.diag(slopes)
                row[active] = -np.linalg.solve(matrix, H[active, target])
            bounds.append(np.maximum(row, 0.) @ limits+np.minimum(row, 0.) @ limits[:, ::-1])
    return [float(np.min(bounds)), float(np.max(bounds))]


def record(traces, f, radius, lower, bath, band, low, high, i, hz):
    states = ["open" if x > 0 else "loaded" if y > radius else "uncertain"
              for x, y in zip(lower, f.min(axis=0))]
    for k, (state, trace) in enumerate(zip(states, traces)):
        pair = (speed(k, states, f, radius, bath, band, low, high)
                if state == "uncertain" else None)
        if trace and trace[-1]["state"] == state:
            trace[-1]["end_s"] = (i+1)/hz
            if pair is not None:
                a, b = trace[-1]["speed_nm_s"]
                trace[-1]["speed_nm_s"] = [min(pair[0], a), max(pair[1], b)]
        else:
            trace.append(dict(start_s=i/hz, end_s=(i+1)/hz, state=state, speed_nm_s=pair))


def events(trace):
    """Isolate all simple transitions or retain an unresolved span."""
    result = []
    for j, run in enumerate(trace):
        if run["state"] != "uncertain":
            continue
        a, b = run["speed_nm_s"]
        kind = "unresolved"
        if 0 < j < len(trace)-1:
            left, right = trace[j-1]["state"], trace[j+1]["state"]
            if left == right and (a > 0 or b < 0):
                kind = "none"
            elif left == "open" and right == "loaded" and a > 0:
                kind = "entry"
            elif left == "loaded" and right == "open" and b < 0:
                kind = "release"
        result.append(dict(run, event=kind))
    return dict(windows=result, complete=bool(trace) and all(
        r["event"] != "unresolved" for r in result))
