"""Replace only the stored capacities on the isothermal middle-root coupon."""
import argparse
from fractions import Fraction as F
import json
from unittest.mock import patch

import numpy as np

from os_physics import assembly, _stop_feedback
from .shoe_separatrix import trial, request


def exact(x, cells, cv):
    """Rational signed triple product, exact nodal accumulation on stored geometry."""
    coords = [list(map(F, row)) for row in x.tolist()]
    result = [F(0)]*len(coords)
    for i, j, k, m in cells:
        a, b, c = [[u-v for u, v in zip(coords[t], coords[i])] for t in (j, k, m)]
        volume = abs(sum(a[d]*(b[(d+1)%3]*c[(d+2)%3]-c[(d+1)%3]*b[(d+2)%3])
                         for d in range(3)))/6
        if not volume:
            raise ValueError("zero volume")
        for t in (i, j, k, m):
            result[t] += F(cv)*volume/4
    return result


def run(method, tolerance=1.e-8, offset=0., steps=1, uniform=False):
    data = request(tolerance, offset, steps)
    if data["isothermal_groups"] != [list(range(8))]:
        raise ValueError("bulk cancellation needs one isothermal group")
    original = assembly._conduction
    measurements = {}

    def instrument(x, cells, ids, k, times_s=None, capacity_J_m3K=None, *, law=None):
        h, operators, cap = original(x, cells, ids, k, times_s, capacity_J_m3K, law=law)
        if times_s is None:
            return h, operators, cap
        cv, = capacity_J_m3K
        target = exact(x, cells, float(cv))
        if method == "triple":
            cap = np.zeros_like(cap)
            for cell in cells:
                a, b, c = x[cell[1:]]-x[cell[0]]
                volume = abs(a @ np.cross(b, c))/6
                cap[cell] += cv*volume/4
        elif method == "rounded":
            cap = np.array(list(map(float, target)))
        elif method != "native":
            raise ValueError("unknown capacity assembly")
        differences = [F(v)-q for v, q in zip(cap.tolist(), target)]
        measurements.update(total_error_J_K=float(sum(differences)),
                            peak_error_J_K=float(max(map(abs, differences))))
        if uniform:
            h = h*0.
            h.eliminate_zeros()
        return h, operators, cap

    feedback = _stop_feedback.LocalFeedback
    advance = feedback.advance
    def watch(self, *args):
        factor = args[-1]
        def observe(a, hint):
            direct = factor(a, hint)
            def apply(rhs):
                x = direct(rhs)
                measurements.setdefault("first_trial_K", float(args[1][0]+x[0]))
                return x
            return apply
        return advance(self, *args[:-1], observe)

    with patch.object(assembly, "_conduction", instrument), patch.object(feedback, "advance", watch):
        result = trial(tolerance, offset, steps)
    if not measurements:
        raise ValueError("capacity assembly not observed")
    return dict(result, method=method, uniform=uniform, **measurements)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tolerance", type=float, default=1e-8)
    parser.add_argument("--offset", type=float, default=0.)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--uniform", action="store_true")
    opts = vars(parser.parse_args())
    for method in ("native", "triple", "rounded"):
        row = run(method, **opts)
        print(json.dumps(row, allow_nan=False), flush=True)
