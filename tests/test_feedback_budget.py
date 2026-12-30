import unittest

from benchmarks.feedback_stack import setup
from os_physics.feedback import iterate


def opposed(requests):
    rows = []
    for i, request in enumerate(requests):
        ray, = request["rays"]
        p, x = ray["power_W"], ray["point_m"]
        a = p/4
        err = (-1)**i * 6e-11
        band = dict(incident_W=p, absorbed_W=a, reflected_W=p-a+err, transmitted_W=0.,
                    uncovered_W=0.)
        heat = dict(frame="bench", source="synthetic", points_m=[x], power_W=[a], total_W=a)
        rows.append(dict(input=request, result=dict(bands={"green": band}, heat=heat,
                                                     centroid_m=x, balance_error_W=-err)))
    return rows


class OpticalBudget(unittest.TestCase):
    def test_opposite_defects(self):
        case, beam, law = setup(45., 1)
        data = iterate(case, beam, opposed, **law)
        for row in data["trace"]:
            self.assertAlmostEqual(row["optical_defect_W"], 1.2e-10, delta=1e-16)
            self.assertLess(abs(row["balance_W"]), 1e-12)
        with self.assertRaisesRegex(ValueError, "optical budget"):
            iterate(case, beam, opposed, optical_budget_W=1e-10, **law)

    def test_nonfinite(self):
        case, beam, law = setup(45., 1)
        for kw in (dict(optical_budget_W=float("nan")), dict(tolerance_K=float("inf")),
                   dict(dn_per_K=[float("nan")])):
            with self.assertRaises(ValueError):
                iterate(case, beam, None, **{**law, **kw})
