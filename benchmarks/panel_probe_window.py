"""Correct two-path step weights for delayed, equally spaced rectangular exposures."""
import argparse
import json
from os_physics.probe_step import attenuation, infer_window as study
from .panel_probe_step import synthetic


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="panel_probe_step input, default synthetic at 10 nK")
    parser.add_argument("--delay-s", nargs=2, type=float, default=[0., 0.])
    parser.add_argument("--width-s", nargs=2, type=float, default=[0., 0.])
    args = parser.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            record = json.load(source)
    else:
        record = synthetic()
    print(json.dumps(study(record, args.delay_s, args.width_s), allow_nan=False))
