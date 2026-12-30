"""Separate x, y and mixed grid effects on one uninterrupted stiffness ramp."""
import argparse
import json

from benchmarks.bow_feedback_terms import request
from os_physics import solve


def case(mx, my):
    model = request(2, 1)
    spec = model["switch"]
    spec["grid"]["heat_cells"] = [mx, my, 3]
    spec["ends_us"] = [.25, .5, .75]
    return model


def readings(run):
    for row, angle in zip(run["coupled"]["windows"], run["feedback_rad"], strict=True):
        mean = row["mean_patch_delta_K"]
        terms = row["feedback_terms_rad"]
        yield dict(window_us=row["window_us"],
                   top_contrast_K=mean["center"][1]-mean["outer"][1],
                   feedback_rad=angle, lateral_rad=terms["lateral"],
                   closure_rad=sum(terms.values())-angle,
                   balance_J=row["balance_J"])


def contrasts(base, x, y, xy):
    """Forward differences at the coarse corner plus the nonadditive remainder."""
    for rows in zip(base, x, y, xy, strict=True):
        window = rows[0]["window_us"]
        if any(row["window_us"] != window for row in rows):
            raise ValueError("grid comparisons must use the same exposure windows")
        result = dict(window_us=window)
        for field in ("top_contrast_K", "feedback_rad", "lateral_rad"):
            a, b, c, d = (row[field] for row in rows)
            result[field] = dict(x=b-a, y=c-a, mixed=(d-c)-(b-a))
        yield result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", type=int, nargs=2, metavar=("MX", "MY"))
    args = parser.parse_args()
    if args.emit:
        print(json.dumps(case(*args.emit)))
    else:
        corners = []
        for mx, my in [(1, 1), (2, 1), (1, 2), (2, 2)]:
            run = solve(case(mx, my))["switch"]
            corners.append(list(readings(run)))
            print(json.dumps(dict(grid=run["grid"], readings=corners[-1]),
                             allow_nan=False), flush=True)
        print(json.dumps(dict(contrasts=list(contrasts(*corners))), allow_nan=False))
