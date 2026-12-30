"""Constrain a two-path thermometer from an independent, uniform temperature step."""
import argparse
import json
import math

from os_physics.probe_step import _bounds, infer


def synthetic(fast_s=.0025, slow_s=.0045, fast_weight=.75, period_s=.003, error_K=1e-8):
    """Cold equilibrium, instantaneous +1 K step at t=0, additive readout offset."""
    if not (0 < fast_s <= slow_s < math.inf and 0 <= fast_weight <= 1
            and 0 < period_s < math.inf):
        raise ValueError("check time constants, fast fraction and period")
    samples = [301-fast_weight*math.exp(-i*period_s/fast_s)
               -(1-fast_weight)*math.exp(-i*period_s/slow_s) for i in range(7)]
    return dict(samples_K=samples, period_s=period_s, error_K=error_K)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--file", help="JSON with samples_K, period_s and error_K")
    parser.add_argument("--error-K", type=float, nargs="+", help="synthetic sample error radii")
    args = parser.parse_args()
    if args.file and args.error_K:
        parser.error("use the error in the file for external inputs")
    if args.file:
        with open(args.file, encoding="utf8") as source:
            records = [json.load(source)]
    else:
        records = [synthetic(error_K=e) for e in args.error_K or [1e-8, 1e-6, 1e-4]]
    for record in records:
        print(json.dumps(dict(input=record, bounds=infer(**record)), allow_nan=False))
