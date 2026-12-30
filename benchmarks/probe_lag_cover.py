"""Subdivide a one-percent slow path tolerance under two calibration records."""
import argparse
import json

from .probe_lag_box import request as rectangle


def request(levels=6):
    case = rectangle(slow=[.99, 1.01])
    case.update(operation="cover_lags")
    case["options"].update(lag_levels=levels)
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, default=6)
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))
