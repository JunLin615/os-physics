"""Emit a stop_starts run close to the decimal design fold."""
import json

from fractions import Fraction as F

from .shoe_residual_bands import BETA, FOLD
from .shoe_separatrix import request


def case():
    model = request(.01)
    model["times_s"] = [0., float(FOLD-F(1, 10**10))]
    return dict(model=model, initial_Pa=[float(5*BETA)], tolerances_Pa=[.01, .0001],
                iteration_traces=True)


if __name__ == "__main__":
    print(json.dumps(case(), allow_nan=False))
