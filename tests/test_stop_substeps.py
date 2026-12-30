import numpy as np
import unittest

from benchmarks.stop_crossing import model
from os_physics import solve
from os_physics._crossings import locate


class Substeps(unittest.TestCase):
    def test_two_crossings_in_one_step(self):
        # A smooth nonlinear response to a single interpolated temperature.
        def resolve(t):
            return dict(stop_resultants=[dict(normal_force_N=float((t[0]-301)**2-1))])
        def sample(count):
            request = dict(stop=0, compression_N=.75, tolerance_s=1.e-6, substeps=count)
            return locate({"g": request}, {"stops": [{}]}, [0., 2.],
                          [[300.], [302.]], [], resolve)["g"]
        self.assertEqual(sample(1)["crossings"], [])
        refined = sample(2)
        self.assertEqual([x["entering"] for x in refined["crossings"]], [True, False])
        for event, exact in zip(refined["crossings"], [.5, 1.5]):
            self.assertLessEqual(event["bracket_s"][0], exact)
            self.assertGreaterEqual(event["bracket_s"][1], exact)
        self.assertEqual(refined["trapezoid_N_s"], 1.)
        with self.assertRaisesRegex(ValueError, "substeps"):
            sample(False)

    def test_event_aligned(self):
        case = model()
        spec = case["thermal"]["stop_crossings"]["readout"]
        spec["substeps"] = 12
        result = solve(case)
        row = result["fields"]["stop_crossings"]["readout"]
        self.assertEqual(len(row["crossings"]), 2)
        self.assertAlmostEqual(row["trapezoid_N_s"], 2696.540880503145)
        self.assertEqual(row, solve(result["case"])["stop_crossings"]["readout"])
        np.testing.assert_allclose(row["intervals"][0]["compression_N"],
                                   row["intervals"][1]["compression_N"][::-1], atol=1e-9)
