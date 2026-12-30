"""Cover one common timing shift across a sequence of probe exposures."""
import argparse
import json
from os_physics.probe_step import shifted, cover_shift as study
from .panel_variable_windows import synthetic


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="panel_variable_windows input with degenerate ranges")
    parser.add_argument("--mean-s", nargs="+", type=float, default=[.003, .0031])
    parser.add_argument("--spread-s", type=float, default=.001)
    parser.add_argument("--fast-weight", type=float, default=.75)
    parser.add_argument("--shifts-s", type=float, nargs=2, default=[-.0002, .0002])
    parser.add_argument("--levels", type=int, default=10)
    parser.add_argument("--rates", type=float, nargs=2, default=[1., 1.])
    args = parser.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            data = json.load(source)
    else:
        data = synthetic()
    for mean in args.mean_s:
        r = study(data, mean, args.spread_s, args.fast_weight, args.shifts_s, args.levels, args.rates)
        print(json.dumps(r, allow_nan=False))
