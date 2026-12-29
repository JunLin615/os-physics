import json
from math import pi
import unittest

from benchmarks.feedback_exchange import inputs, record, replay


def constant_fraction(query):
    if isinstance(query, dict):
        samples = [dict(shift_rad=4*pi*d[2]/600e-9)
                   for d in query["surface"]["displacement_m"]]
        return dict(result=dict(samples=samples))
    rows = []
    for request in query:
        ray, = request["rays"]
        p = ray["power_W"]
        point = ray["point_m"]
        heat = dict(frame="bench", source="synthetic", points_m=[point],
                    power_W=[p/4], total_W=p/4)
        band = dict(incident_W=p, reflected_W=.75*p, transmitted_W=0.,
                    absorbed_W=p/4, uncovered_W=0.)
        result = dict(heat=heat, centroid_m=point, balance_error_W=0., bands=dict(green=band))
        rows.append(dict(input=request, result=result))
    return rows


class Exchange(unittest.TestCase):
    def setUp(self):
        case, beam, law = inputs()
        law["relaxation"] = 1.
        self.data = json.loads(json.dumps(record([case, beam, law], constant_fraction, {})))

    def test_roundtrip(self):
        result = replay(self.data)
        self.assertEqual(result["calls"], 3)
        self.assertAlmostEqual(result["last"]["absorbed_W"], .25)
        self.assertLess(abs(result["gauge"]["closure_rad"]), 1e-10)

    def test_order_and_length(self):
        calls = self.data["calls"]
        for bad in (calls[::-1], calls[:-1], calls+calls):
            with self.assertRaisesRegex(ValueError, "optical"):
                replay(dict(self.data, calls=bad))

    def test_changed_result(self):
        self.data["expected"]["surface"]["temperature_K"][0] += 1.
        with self.assertRaisesRegex(ValueError, "surface"):
            replay(self.data)
