"""Distinguish band coherence and physical cancellation on two sensor arrays."""
import argparse
import json

from os_physics import solve
if __package__:
    from .graded_modes import case
else:
    from graded_modes import case


def study():
    model = case()
    model["cross_spectrum"].update(frequencies_Hz=[1074., 1090., 1106.], subdivisions=8,
                                    bands_Hz=[[1074., 1106.]])
    model["exposure"] = dict(model["exposure"], far_offset_s=0.,
                             windows_s=[[0., .0000625, offset, offset+.0000625]
                                        for offset in (0., .00009, .5/1090)])
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    model = study()
    print(json.dumps(model if args.emit else solve(model)["bands"][0], allow_nan=False))
