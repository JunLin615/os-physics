"""Conditional voltage interpretation of two already scored Type T records."""
import argparse
import json
from pathlib import Path

import numpy as np

from os_physics.type_t import solve
from .fin_causal import records


def remap(runs, terminal_C):
    """Assume both channels use zero compensation and room-temperature terminals."""
    def inverse(channel):
        codes, indices = np.unique(channel, return_inverse=True)
        rises = [solve(reference_C=terminal_C, compensation_C=0.,
                       indicated_C=float(x))["rise_K"] for x in codes]
        return np.asarray(rises)[indices]

    return [(t, inverse(a), inverse(b)) for t, a, b in runs]


def study(runs, terminal_C):
    converted = remap(runs, terminal_C)
    channels = []
    for j in (1, 2):
        x = np.concatenate([row[j] for row in runs])
        y = np.concatenate([row[j] for row in converted])
        if np.ptp(x) == 0:
            raise ValueError("need distinct indications for a chord")
        slope = (y[x.argmax()]-y[x.argmin()])/np.ptp(x)
        offset = y[x.argmin()]-slope*x.min()
        residual = y-(offset+slope*x)
        # A line fitted at the extremes leaves the largest chord deviation.
        # A shifted chord gives an upper bound on minimax affine error.
        peak = int(abs(residual).argmax())
        channels.append(dict(channel=j+1, chord_slope=float(slope), offset_K=float(offset),
                             max_change_K=float(max(abs(y-x))), witness_C=float(x[peak]),
                             affine_floor_K=float(abs(residual[peak])/2),
                             affine_upper_K=float(np.ptp(residual)/2)))
    return dict(terminal_C=terminal_C, compensation_C=0., channels=channels)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("first", type=Path)
    p.add_argument("second", type=Path)
    p.add_argument("--terminal-C", type=float, nargs="+", default=[20., 25., 30.])
    args = p.parse_args()
    samples = records(args.first, args.second)
    print(json.dumps([study(samples, t) for t in args.terminal_C], allow_nan=False))
