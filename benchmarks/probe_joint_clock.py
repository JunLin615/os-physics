"""Synthetic shared clock check across a linear rise and a pulse."""
import argparse
import json

from .panel_ramp_clock import request as ramp
from .probe_trapezoid import request as pulse


def request(offset_s=0.):
    case = ramp()
    other = pulse()
    for start, _ in other["record"]["windows_s"]:
        start[:] = [t-offset_s for t in start]
    # Give the second instrument run a different gain and zero.
    other["record"]["samples_K"] = [295+2*(x-300) for x in other["record"]["samples_K"]]
    options = case["options"]
    options.update(shifts=[-.0001, .0001], levels=6,
                   companions=[dict(record=other["record"],
                                    **{key: other["options"][key] for key in
                                       ("rise_s", "initial_fractions", "pulse_s")})])
    return case


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offset-s", type=float, default=0.)
    print(json.dumps(request(**vars(parser.parse_args())), allow_nan=False))
