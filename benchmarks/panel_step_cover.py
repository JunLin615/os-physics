"""Cover a continuous two-path step calibration range by adaptive subdivision."""
import argparse
import json
from os_physics.probe_step import cover_paths as cover, halves
from .panel_probe_step import synthetic


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--file", help="panel_probe_step input, default synthetic with 100 µK error")
    p.add_argument("--mean-s", type=float, nargs="+", default=[.003, .0031])
    p.add_argument("--spread-s", type=float, nargs=2, default=[0., .0014])
    p.add_argument("--fast-weight", type=float, nargs=2, default=[0., 1.])
    p.add_argument("--levels", type=int, default=6)
    args = p.parse_args()
    if args.file:
        with open(args.file, encoding="utf8") as source:
            record = json.load(source)
    else:
        record = synthetic(error_K=.0001)
    for mean in args.mean_s:
        r = cover(record, mean, args.spread_s, args.fast_weight, args.levels)
        print(json.dumps(r, allow_nan=False), flush=True)
