"""Fixed corner measurements on the five registered tetrahedral meshes."""
import argparse
from itertools import product
import json

from os_physics import solve
from .layer_sections import case


def model(a, t, hot=True):
    data = case(a, t, hot)
    sections = {}
    for n, m in ((1, 1), (1, 2), (2, 2)):
        for i, j in product(range(2), repeat=2):
            peak = [0., i*.01, j*.01]
            lo = [0., i*(4-n)/400, j*(4-m)/400]
            hi = [0., (4 if i else n)/400, (4 if j else m)/400]
            sections[f"d{n}{m}-{i}{j}"] = dict(frame="plate", lower_m=lo, upper_m=hi,
                                               taper_peak_m=peak, side="+")
    data["stress_sections"] = sections
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    if parser.parse_args().emit:
        print(json.dumps(model(6, 2), allow_nan=False))
    else:
        for a, t in ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2)):
            rows = solve(model(a, t))["mechanics"]["stress_sections"]
            print(json.dumps(dict(shape=[a, t, t], MPa={k: v["mean_stress_Pa"][0]/1e6
                                                        for k, v in rows.items()}), allow_nan=False))
