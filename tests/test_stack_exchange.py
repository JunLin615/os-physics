import unittest

from os_physics import examples, photonics


class Exchange(unittest.TestCase):
    def test_round_trip(self):
        case = examples.solve("workflow/stack_scan")["steps"]["mount"]["fields"]["case"]
        jobs = photonics.stack_requests(case)
        self.assertEqual(len(jobs), 4)
        reply = []
        for job in jobs:
            request = job["request"]
            power = request["rays"][0]["power_W"]
            watts = job["expected_W"]
            band = dict(incident_W=power, uncovered_W=0.,
                        **{k+"_W": v for k, v in watts.items()})
            point = [0., 0., 0.]
            heat = dict(frame="bench", points_m=[point], power_W=[watts["absorbed"]],
                        total_W=watts["absorbed"])
            reply.append(dict(input=request, result=dict(heat=heat, bands=dict(local=band),
                              centroid_m=point, balance_error_W=0.)))
        self.assertTrue(photonics.check_stacks(case, reply)["within"])
        with self.assertRaisesRegex(ValueError, "differs"):
            photonics.check_stacks(case, reply[::-1])
        band["reflected_W"] += .001
        band["transmitted_W"] -= .001
        result = photonics.check_stacks(case, reply)
        self.assertFalse(result["within"])
        self.assertAlmostEqual(result["max_error_W"], .001)
        heat["frame"] = "wrong"
        with self.assertRaisesRegex(ValueError, "translated"):
            photonics.check_stacks(case, reply)
