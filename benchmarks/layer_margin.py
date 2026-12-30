"""Independent LP for the extra section-model error required by one meter."""
import json

from scipy.optimize import linprog

from os_physics import solve
from .layer_meter import meter


def reference(rows, spec):
    # h = 1/gain, v = zero/gain, delta = extra model error.
    lo, hi = spec["zero_N"]
    A = [[lo, -1, 0], [-hi, 1, 0]]
    b = [0., 0.]
    for key, record in spec["observations"].items():
        reading = record["value_N"]
        e = record["error_N"]
        f = rows[key]["positive_normal_force_N"]["xyz".index(spec["axis"])]
        r = spec["model_error_N"][key]
        A.extend([[reading-e, -1, -1], [-reading-e, 1, -1]])
        b.extend([f+r, -f+r])
    a, z = spec["gain"]
    result = linprog([0, 0, 1], A_ub=A, b_ub=b,
                     bounds=[(1/z, 1/a), (None, None), (0, None)])
    if not result.success:
        raise ArithmeticError(result.message)
    return result.fun


def study(a, t, hot, center):
    model = meter(a, t, hot, center)
    fields = solve(model)["mechanics"]
    report = fields["section_meter"]
    value = reference(fields["stress_sections"], model["section_meter"])
    return dict(shape=[a, t, t], heated=hot, center_N=center, compatible=report["compatible"],
                minimum_extra=report["minimum_extra"], lp_N=value)


if __name__ == "__main__":
    for hot in (False, True):
        for a, t in ((2, 1), (4, 1), (2, 2), (4, 2), (6, 2)):
            for center in (83.5, 91.5):
                print(json.dumps(study(a, t, hot, center), allow_nan=False), flush=True)
            if not hot:
                break
