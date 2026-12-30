"""Test duration and weight ranges against an independent step with one gain and offset."""
import argparse
import json
from os_physics.probe_step import fit, response_box, fit_paths as study
from .panel_probe_step import synthetic


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="panel_probe_step input, default synthetic with 100 µK error")
    parser.add_argument("--mean-s", type=float, nargs="+", default=[.003, .0031])
    parser.add_argument("--spread-s", type=float, nargs=2, default=[0., 9.8e-6])
    parser.add_argument("--fast-weight", type=float, nargs=2, default=[0., 1.])
    args = parser.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            record = json.load(source)
    else:
        record = synthetic(error_K=.0001)
    for mean in args.mean_s:
        print(json.dumps(study(record, mean, args.spread_s, args.fast_weight), allow_nan=False))
