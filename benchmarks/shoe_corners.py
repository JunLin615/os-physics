"""Directional mixed differences of the one-second release threshold."""
import json
from itertools import product

from .fixture_joint import contrasts
from .shoe_gap import crossing


def study():
    values, trials = {}, []
    for idx in product((0, 1), repeat=3):
        shape = tuple(n*(1+i) for i, n in zip(idx, (2, 2, 1)))
        row = crossing(shape, bounds_um=(5., 5.7), condensed=True)
        trials.append(row)
        if "crossing_um" in row:
            values[idx] = 1000*row["crossing_um"]
    d = contrasts(values, "xyz")
    report = dict(trials=trials, differences_nm=d)
    if None not in d.values():
        report.update(additive_nm=sum(d[k] for k in ("base", "x", "y", "z")),
                      joint_nm=values[1, 1, 1])
    return report


if __name__ == "__main__":
    print(json.dumps(study(), allow_nan=False))
