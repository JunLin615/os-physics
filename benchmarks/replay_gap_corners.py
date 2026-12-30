"""Compare all wedge corners with a flat interior-gradient witness."""
import argparse
from itertools import product
import json

from benchmarks.replay_gap_energy import study


def sweep(shape, level, depth):
    cases = [*product((-1, 1), repeat=3), (1, 0, 0)]
    rows = [dict(signs=case, **study(level, depth, shape=shape, signs=case)) for case in cases]
    result = dict(shape=shape, rows=rows)
    if all("equilibrium_force_N" in row for row in rows):
        result["flat_below_every_corner"] = rows[-1]["equilibrium_force_N"][1] < min(
            row["equilibrium_force_N"][0] for row in rows[:-1])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shape", nargs=3, type=int, default=[4, 2, 1])
    parser.add_argument("--level", type=int, default=6)
    parser.add_argument("--depth", type=int, default=10)
    print(json.dumps(sweep(**vars(parser.parse_args())), allow_nan=False))
