"""Finite rear heat transfer and a midpoint wire mass on the synthetic panel."""
import argparse
import json

import numpy as np
from scipy.linalg import eigh

from os_physics._panel_history import _coverage
from .panel_bead_tensor import system


def network(nx, ny, sink, wire, shield=True, h=1e4, lead=.01):
    """Return M, K, q with the bead last and the optional wire just before it."""
    if not 0 <= wire < np.inf or (wire and not lead):
        raise ValueError("give finite nonnegative wire J/K and connect any mass")
    M, K, q = system(nx, ny, h, lead, shield, sink=sink)
    if wire:
        # Preserve DC loss and the existing bead mass when splitting the lead.
        M, K = [np.pad(a, ((0, 1), (0, 1))) for a in (M, K)]
        M[-1, -1], M[-2, -2] = M[-2, -2], wire
        K[[-2, -1]] = K[[-1, -2]]
        K[:, [-2, -1]] = K[:, [-1, -2]]
        K[-2:, -2:] += lead*np.array([[4., -2.], [-2., 1.]])
        q = np.append(q, 0.)
    return M, K, q


def compare(nx, ny, sink=1000., wire=.002, shield=True, threshold=.45, late=5.):
    """Rise in kelvin relative to 300 K, hot time only over the first 200 ms."""
    if not 0 < threshold < np.inf or not .2 <= late < np.inf:
        raise ValueError("check positive threshold rise and late time >= 0.2 s")
    M, K, q = network(nx, ny, sink, wire, shield)
    rate, v = eigh(K, M)
    if min(rate) <= 0:
        raise ArithmeticError("expected strictly decaying modes")
    slope = (v.T @ q)*v[-1]
    rise = slope*(-np.expm1(-.1*rate)/rate)
    switch = float(rise.sum())
    alarms = [_coverage(rate, d, initial, .1, threshold, 1e-9, allowance_K=1e-10)
              for d, initial in ((slope, 0.), (-rate*rise, switch))]
    return dict(nx=nx, ny=ny, sink_W_m2K=sink, wire_J_K=wire, shield=shield,
                threshold_rise_K=threshold, switch_K=switch, final_K=float(rise @ np.exp(-.1*rate)),
                late_s=late, late_K=float(rise @ np.exp(-rate*(late-.1))),
                alarms=alarms, hot_s=np.sum([a["duration_s"] for a in alarms], axis=0).tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nx", nargs="+", type=int, default=[4, 8])
    parser.add_argument("--ny", nargs="+", type=int, default=[10, 20])
    parser.add_argument("--wire", nargs="+", type=float, default=[0., .002])
    parser.add_argument("--sink", nargs="+", type=float, default=[0., 1000.])
    parser.add_argument("--unshielded", action="store_true")
    a = parser.parse_args()
    for nx in a.nx:
        for ny in a.ny:
            for sink in a.sink:
                for wire in a.wire:
                    print(json.dumps(compare(nx, ny, sink, wire, not a.unshielded),
                                     allow_nan=False), flush=True)
