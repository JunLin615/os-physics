"""Fixed cut resultants at a clamp and a bonded interface."""
import argparse
import json

from os_physics import solve
from .layer_spatial import model_for


def case(axial=2, transverse=1, heated=True):
    model, _ = model_for(axial, transverse, heated)
    for key in ("stress_points", "stress_extrema", "peak_band_Pa"):
        del model[key]
    sections = model["stress_sections"] = {}
    for name, x, a, b in (("full", .01, 0., .01), ("center", .01, .0025, .0075),
                          ("corner", .01, 0., .0025), ("clamp", 0., 0., .0025)):
        for side in ("-+" if x else "+"):
            sections[name+side] = dict(frame="plate", lower_m=[x, a, a],
                                       upper_m=[x, b, b], side=side)
    return model


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(), allow_nan=False))
    else:
        for a, t in ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2)):
            for hot in (False, True):
                rows = solve(case(a, t, hot))["mechanics"]["stress_sections"]
                print(json.dumps(dict(shape=[a, t, t], heated=hot, sections=rows),
                                 allow_nan=False), flush=True)
