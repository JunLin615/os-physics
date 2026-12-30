"""Test thermal tail contraction with partial redistribution of child sources."""
import argparse
import json

import numpy as np

from .feedback_solid_rebalance import balance, kernel, remainder
from .feedback_solid_source import study as crossings


def study(m=4, modes=1024, split=2, watts=3.995, fractions=(0., .5, 1.)):
    result = crossings(m, modes, split, watts, fractions)
    n = m*split
    G = kernel(n, modes, paired=True)
    E = remainder(n, modes, odd_x=False)
    parent = np.repeat(np.arange(m), split)
    ids = (m*parent[:, None]+parent).ravel()
    average = (ids[:, None] == ids)/split**2
    for row in result["rows"]:
        x = row["fraction"]
        mix = (1-x)*average+x*np.eye(n*n)
        for trial in row["trials"]:
            if "unresolved" in trial:
                continue
            try:
                T = np.array(trial["temperature_K"])
                tail = balance(G, E, T, watts, curvature=True, redistribution=mix)
                trial["tail"] = tail
                if "mean_radius_K" in tail:
                    r = tail["mean_radius_K"]
                    trial["mean_interval_K"] = [float(T.mean()-r), float(T.mean()+r)]
            except (ArithmeticError, ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
                trial["tail"] = dict(unresolved=str(exc))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--m", type=int, default=4)
    p.add_argument("--modes", type=int, default=1024)
    p.add_argument("--split", type=int, default=2)
    p.add_argument("--watts", type=float, default=3.995)
    p.add_argument("--fractions", type=float, nargs="+", default=[0., .5, 1.])
    print(json.dumps(study(**vars(p.parse_args())), allow_nan=False))
