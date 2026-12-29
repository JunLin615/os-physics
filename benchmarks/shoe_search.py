"""Find a hidden pair of contacting equilibria in a synthetic scalar thermal step."""
import argparse
from functools import lru_cache
import json
import math

from scipy.optimize import brentq, minimize_scalar

from os_physics import solve
from .shoe_folds import substitute
from .shoe_seeded import request
from .shoe_tree import FAILURES


def search(dt_s=1.520545832640562, lower_K=312., upper_K=317., tolerance_J=1e-9):
    """Seek one interior minimum and bracket either side using the production fields."""
    if (not all(math.isfinite(v) and v > 0 for v in (dt_s, lower_K, upper_K, tolerance_J))
            or not 300 < lower_K < upper_K <= 320):
        raise ValueError("positive step and tolerance, search within (300,320] K required")

    @lru_cache(None)
    def residual(temp):
        return substitute(float(temp), dt_s)["residual_J"]

    row = dict(dt_s=dt_s, bounds_K=[lower_K, upper_K], tolerance_J=tolerance_J,
               detached_K=300., brackets=[])
    try:
        row["endpoint_J"] = [residual(lower_K), residual(upper_K)]
        # Optimize a temperature increment to avoid a relative tolerance on 300 K.
        trial = minimize_scalar(lambda x: residual(lower_K+x), bounds=(0., upper_K-lower_K),
                                method="bounded", options={"xatol": 1e-10})
        if not trial.success:
            raise RuntimeError(trial.message)
        center = lower_K+float(trial.x)
        row.update(minimum_K=center, minimum_J=residual(center))
        if abs(residual(center)) <= tolerance_J:
            raise ArithmeticError("minimum within tolerance, multiplicity unresolved")
        for a, b in ((lower_K, center), (center, upper_K)):
            bracket = dict(bounds_K=[a, b])
            row["brackets"].append(bracket)
            try:
                if min(abs(residual(a)), abs(residual(b))) <= tolerance_J:
                    raise ArithmeticError("endpoint within tolerance")
                if residual(a)*residual(b) >= 0:
                    raise ArithmeticError("no sign change")
                root = brentq(residual, a, b, xtol=1e-12)
                bracket.update(root_K=root, residual_J=residual(root))
                if abs(residual(root)) > tolerance_J:
                    raise ArithmeticError("root residual exceeds tolerance")
                fields = solve(request(dt_s, root))
                bracket.update(right_K=[v[1] for v in fields["history_K"]],
                               mismatch_K=fields["history_K"][1][1]-root,
                               imbalance_J=[r["imbalance_J"] for r in fields["intervals"]])
            except FAILURES as exc:
                bracket["unresolved"] = str(exc)
    except FAILURES as exc:
        row["unresolved"] = str(exc)
    row["evaluations"] = residual.cache_info().misses
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, value in (("dt-s", 1.520545832640562), ("lower-K", 312.),
                       ("upper-K", 317.), ("tolerance-J", 1e-9)):
        parser.add_argument("--"+key, type=float, default=value)
    print(json.dumps(search(**vars(parser.parse_args())), allow_nan=False))
