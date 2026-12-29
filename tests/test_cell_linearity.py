from copy import deepcopy
import unittest

import numpy as np
from benchmarks.cell_linearity import case
from os_physics import solve
from os_physics.identify import solve as identify


class Linearity(unittest.TestCase):
    def test_combined_loadings(self):
        model = case()["experiments"][0]["model"]
        data = model["restraint"]
        data.update(force_gain=1.03, sources=dict(shared=dict(sensor_K=[.25], final_K=[.1])))
        result = solve(model)["restraint"]
        self.assertAlmostEqual(result["unloaded_shared_N"]["shared"][0], .1)
        self.assertEqual(result["margin_N"][0], 3000.-abs(result["reaction_N"][0]))
        def independent(step):
            row = deepcopy(model)
            row["restraint"]["final_K"][0] += step*.1
            force = solve(row)["restraint"]["reaction_N"][0]
            return 1.03*force + 3e-6*force**2 + .4*(-5+step*.25)
        derivative = (independent(.01)-independent(-.01))/.02
        self.assertAlmostEqual(result["indicated_shared_N"]["shared"][0], derivative, places=6)
        self.assertAlmostEqual(result["indicated_covariance_N2"][0][0], derivative**2, places=5)
        self.assertAlmostEqual(result["indicated_N"][0], independent(0))

    def test_limits(self):
        for update in (dict(range_N=100.),dict(range_N=0),dict(quadratic_per_N=1/5000),
                       dict(quadratic_per_N=-1/5000),dict(quadratic_per_N=False)):
            model = case()["experiments"][0]["model"]
            model["restraint"]["linearity"].update(update)
            with self.assertRaises(ValueError):
                solve(model)
        model = case()["experiments"][0]["model"]
        del model["restraint"]["tare"]
        with self.assertRaisesRegex(ValueError, "sensor_K"):
            solve(model)

    def test_worst_holdout(self):
        for correct in (False, True):
            errors = []
            for split in (False, True):
                output = identify(**case(correct,split))
                self.assertEqual(output["rank"], 3)
                errors.append([row["error"] for row in output["holdout"]])
            expected = ([[-11.513, 6.995],[1.106, 2.617]] if correct else
                        [[1.684,-6.868],[-12.379,-1.980]])
            np.testing.assert_allclose(errors, expected, atol=.001)
            self.assertEqual(np.argmin(np.max(np.abs(errors),axis=1)), int(correct))
