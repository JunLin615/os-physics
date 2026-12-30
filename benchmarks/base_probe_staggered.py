"""Predeclared staggered two-axis pulse with unequal exposures and sensor memory."""
import json

import numpy as np
from scipy.linalg import expm

from .base_probe_reversal import COUNT, errors, patch_modes
from .base_probe_ritz_time import reference
from .base_sync import _propagate

TIMES = np.array([0., .002, .005, .008, .013, .040])
DRIVE = np.array([[0., 0.], [1., 0.], [0., -.8], [-.6, 0.], [0., 0.], [0., 0.]])
WINDOWS = np.array([[0., .004], [.004, .011], [.011, .033]])
INITIAL_NM = (40, -25)
INITIAL = np.array(INITIAL_NM)*1e-9
TAU = .005


def memory(windows, initial, tau):
    """Window means of a freely decaying initial sensor value, without resets."""
    a, b = np.asarray(windows, float).T
    if not (0 < tau < np.inf and np.all((0 <= a) & (a < b) & np.isfinite(b))):
        raise ValueError("positive lag and positive windows after initialization required")
    widths = (b-a)/tau
    return np.outer(np.exp(-a/tau)*(-np.expm1(-widths)/widths), initial)


def evaluate(p, count=None):
    square, projection, loads = patch_modes(p, count)
    force = -DRIVE @ loads
    means = np.empty((len(square), len(WINDOWS)))
    for i, value in enumerate(square):
        means[i] = reference([value], [1.], force[:, i:i+1], TIMES, TAU, WINDOWS.ravel(), 35)
    initial = memory(WINDOWS, INITIAL, TAU)
    # Carry the independent homogeneous sensor solution across successive windows.
    state = np.vstack([np.zeros_like(INITIAL), INITIAL])
    offsets = []
    for a, b in WINDOWS:
        state = expm(np.array([[0., 1.], [0., -1/TAU]])*(b-a)) @ state
        offsets.append(state[0].copy()/(b-a))
        state[0] = 0.

    def compare(n):
        residue = means[:n].T @ projection[:, :n].T + initial
        direct = []
        for read in projection:
            areas = _propagate(square[:n], read[:n], force[:, :n], TIMES, WINDOWS.ravel(),
                               20+.0001*square[:n], TAU, False, integrate=True)
            direct.append((np.diff(areas.reshape(WINDOWS.shape))/np.diff(WINDOWS))[:, 0])
        check = np.array(direct).T+offsets
        return residue, float(np.max(abs(check-residue)))

    full, delta = compare(len(square))
    if count is None:
        return full, full, delta
    reduced, other = compare(count)
    return reduced, full, max(other, delta)


def study():
    reduced, low, check5 = evaluate(5, COUNT)
    _, high, check7 = evaluate(7)
    return dict(count=COUNT, windows_s=WINDOWS.tolist(), axes=["y", "z"],
                initial_contribution_m=memory(WINDOWS, INITIAL, TAU).tolist(),
                reduced_m=reduced.tolist(), full_p5_m=low.tolist(), full_p7_m=high.tolist(),
                tail_m=(reduced-low).tolist(), space_m=(low-high).tolist(),
                max_time_discrepancy_m=max(check5, check7), **errors(reduced, high))


if __name__ == "__main__":
    try:
        result = study()
    except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
        result = dict(unresolved=str(exc))
    print(json.dumps(result, allow_nan=False))
