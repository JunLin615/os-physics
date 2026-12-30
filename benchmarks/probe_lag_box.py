"""Check a rectangle of physical time constants on one common affine clock."""
import argparse
import json

from .probe_joint_clock import request as joint


def request(fast=(.99999, 1.00001), slow=(.99999, 1.00001)):
    case = joint()
    case["options"].update(lag_scales=[fast, slow], shifts=[0., 0.])
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fast", nargs=2, type=float, default=[.99999, 1.00001])
    parser.add_argument("--slow", nargs=2, type=float, default=[.99999, 1.00001])
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))
