"""Change one mesh axis at a time at fixed asymmetric trigger witnesses."""
import argparse
import json

import numpy as np

from .base_critical import support
from .base_factor import Elastic, _weights, real
from .base_matrix import taylor

# base_asymmetric --divisions 4, seconds, shared and independent clocks.
CLOCKS = dict(nominal=[.0065, .0145], shared_min=[.007511, .015495],
              shared_max=[.005670368343376679, .013686368343376682],
              independent_min=[.0075125, .0134795], independent_max=[.0054875, .0155205])


def readings(nx, ny, nz, step_s=.0001, degree=24):
    if np.finfo(real).nmant <= 52:
        raise RuntimeError("extended precision required")
    action = Elastic(nx, transverse=(ny, nz))
    boxes = dict(first=(.08, .1, .075, .095), second=(-.01, .01, .075, .095))
    rows, weights = _weights(nx, boxes, {"second"}, transverse=(ny, nz))
    _, _, times, drive, tau = support(1)
    values = taylor(action, action.base, weights, times, drive, 216.83874299135, tau,
                    np.ravel(list(CLOCKS.values())), step_s, degree)
    if not np.isfinite(values).all():
        raise ArithmeticError("nonfinite propagation")
    return dict(cells=[2*nx, ny, nz], free=len(action.base), sensors=rows,
                readings_rad=dict(zip(CLOCKS, map(float, values[::2, 0]-values[1::2, 1]))))


def study(base, fine):
    if fine <= base:
        raise ValueError("fine divisions must exceed base")
    for name, counts in (("base", [base]*3), ("x", [fine, base, base]),
                         ("y", [base, fine, base]), ("z", [base, base, fine]),
                         ("all", [fine]*3)):
        row = readings(*counts)
        check = readings(*counts, .00005, 32)
        changes = {k: check["readings_rad"][k]-v for k, v in row["readings_rad"].items()}
        yield dict(axis=name, samples_s=CLOCKS, **check, step_change_rad=changes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=int, default=2)
    parser.add_argument("--fine", type=int, default=3)
    for row in study(**vars(parser.parse_args())):
        print(json.dumps(row, allow_nan=False), flush=True)
