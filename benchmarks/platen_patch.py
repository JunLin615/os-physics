"""Refine a uniform 2 mm square patch independently of time and plate mesh."""
import json

from .platen_feedback import run


if __name__ == "__main__":
    for n, k, q in ((4, 8, 3), (8, 8, 3), (8, 16, 3), (8, 16, 5), (8, 16, 7)):
        print(json.dumps(run(n, k, width_m=.002, order=q), allow_nan=False), flush=True)
