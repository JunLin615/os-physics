"""Separate in-plane and thickness changes under pressure-dependent cooling."""
import argparse
import json

import numpy as np

from .fixture_feedback import study


def differences(values):
    """Order is coarse, plane only, thickness only, both."""
    a, b, c, d = values
    return dict(plane=b-a, thickness=c-a, interaction=(d-c)-(b-a), joint=d-a)


def compare(method="Q2", plane=(1, 2), layers=(1, 2), **iteration):
    for pair in (plane, layers):
        if (len(pair) != 2 or any(type(n) is not int or n < 1 for n in pair)
                or pair[0] >= pair[1]):
            raise ValueError("need two increasing positive counts per direction")
    if method not in ("Q2", "P1"):
        raise ValueError("expected Q2 or P1")
    rows = []
    for z in layers:
        for p in plane:
            try:
                row = study(method, p, z, p, z, **iteration)
            except (RuntimeError, ArithmeticError, np.linalg.LinAlgError) as exc:
                row = dict(plane=p, layers=z, unresolved=str(exc))
            rows.append(row)
    changes = {}
    if all("unresolved" not in row for row in rows):
        for key in ("tilt_nrad", "total_W", "extra_W"):
            changes[key] = differences([row["history"][-1][key] for row in rows])
        if all("mean_stress_Pa" in row["path"] for row in rows):
            stresses = [np.array(row["path"]["mean_stress_Pa"]) for row in rows]
            changes["mean_stress_Pa"] = {k: v.tolist() for k, v in differences(stresses).items()}
    return dict(method=method, rows=rows, changes=changes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", choices=["P1", "Q2"], default="Q2")
    parser.add_argument("--path-m", type=float, nargs=6, default=argparse.SUPPRESS)
    for name in ("plane", "layers"):
        parser.add_argument("--"+name, nargs=2, type=int, default=(1, 2))
    print(json.dumps(compare(**vars(parser.parse_args())), allow_nan=False))
