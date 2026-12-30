"""Compare printed timestamps with one candidate logger and an ideal timer."""
import argparse
import json
from pathlib import Path

import numpy as np

from .fin_band import blind_phase
from .fin_causal import records


def counter_ticks(count):
    """Sequential binary32 additions and two serial digits, in centiseconds."""
    if type(count) is not int or count < 1:
        raise ValueError("positive record length required")
    elapsed = np.zeros(count, dtype=np.float32)
    elapsed[1:] = np.cumsum(np.full(count-1, .2, dtype=np.float32))
    rounded = elapsed + np.float32(.005)
    whole = np.floor(rounded)
    tenths = (rounded-whole)*10
    units = np.floor(tenths)
    return (100*whole.astype(np.int64) + 10*units.astype(np.int64)
            + np.floor((tenths-units)*10).astype(np.int64))


def ideal_timer(runs):
    """Replace only the time coordinate, preserving readings and run order."""
    return [(np.arange(len(t))/5, a, b) for t, a, b in runs]


def compare(t):
    printed = np.rint(t*100).astype(np.int64)
    if not np.array_equal(t, printed/100):
        raise ValueError("expected centisecond labels")
    ticks = counter_ticks(len(t))
    nominal = np.arange(len(t))*20
    return dict(records=len(t), mismatches=np.flatnonzero(printed != ticks).tolist(),
                irregular_indices=(1+np.flatnonzero(np.diff(printed) != 20)).tolist(),
                max_label_difference_s=int(max(abs(printed-nominal)))/100,
                printed_2_5_Hz=blind_phase(t, 2.5),
                ideal_2_5_Hz=blind_phase(nominal/100, 2.5))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    args = parser.parse_args()
    print(json.dumps([compare(t) for t, _, _ in records(args.first, args.second)]))
