import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.project import run


class Calorimetry(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/calorimetry.json").read_text())

    def test_irregular(self):
        output = run(self.case,"calorimetry")
        # G = 1+t, rise = 2t. Integral t^2+2t^3/3.
        np.testing.assert_allclose(output["coolant_J"],[5/3,23/3])
        first = 4*(1-np.exp(-.75))
        self.assertAlmostEqual(output["predicted_minus_log_J"][0],6-2*first-5/3)

    def test_overlap(self):
        self.case.pop("model")
        self.case["times_s"] = [.2,.8,1.7]
        self.case["inlet"], self.case["outlet"] = self.case["outlet"], self.case["inlet"]
        t = np.array(self.case["times_s"])
        np.testing.assert_allclose(run(self.case,"calorimetry")["coolant_J"],-np.diff(t*t+2*t**3/3))

    def test_reject(self):
        self.case["outlet"]["max_gap_s"] = 1
        with self.assertRaisesRegex(ValueError,"max_gap"):
            run(self.case,"calorimetry")
        self.case["outlet"].pop("max_gap_s")
        self.case["times_s"] = [0,2.1]
        with self.assertRaisesRegex(ValueError,"coverage"):
            run(self.case,"calorimetry")
        self.case["times_s"] = [0,2]
        with self.assertRaisesRegex(ValueError,"identical"):
            run(self.case,"calorimetry")

    def test_cancellation(self):
        self.case["uncertainty"] = dict(source="synthetic",inlet_bias_K=.1,
                                        outlet_bias_K=.1,bias_correlation=1)
        result = run(self.case,"calorimetry")["uncertainty"]
        self.assertEqual(result["total_std_J"],0)

    def test_independent_signs(self):
        self._check_signs()

    def _check_signs(self):
        # Independent two-point errors have the specified moments exactly.
        from itertools import product
        from copy import deepcopy
        self.case["uncertainty"] = dict(source="synthetic",outlet_sample_K=.1,rate_sample_W_K=.02)
        u = run(self.case,"calorimetry")["uncertainty"]
        self.case.pop("uncertainty")
        self.case.pop("model")
        values = []
        for bits in product((-1,1),repeat=6):
            data = deepcopy(self.case)
            for name,signs,std in [("outlet",bits[:3],.1),("rate",bits[3:],.005)]:
                head,*rows = data[name]["csv_text"].splitlines()
                edited = [head]
                for line, sign in zip(rows,signs):
                    t,z = line.split(",")
                    edited.append(f"{t},{float(z)+sign*std}")
                data[name]["csv_text"] = "\n".join(edited)
            values.append(run(data,"calorimetry")["coolant_J"])
        expected = np.cov(values,rowvar=False,bias=True)
        np.testing.assert_allclose(u["covariance_J2"],expected,atol=1e-13)
        self.assertGreater(u["product_covariance_J2"][0][1],0)
        self.assertAlmostEqual(u["total_std_J"], np.std(np.sum(values,axis=1)))

    def test_shared_bias(self):
        self.case["uncertainty"] = dict(source="test",inlet_bias_K=.1,
                                        outlet_bias_K=.1,bias_correlation=-1)
        result = run(self.case,"calorimetry")["uncertainty"]
        self.assertAlmostEqual(result["total_std_J"],.8)
        self.case["uncertainty"]["bias_correlation"] = 1.1
        with self.assertRaisesRegex(ValueError,"correlation"):
            run(self.case,"calorimetry")

    def test_time_constant(self):
        self.case["outlet"]["response_s"] = .5
        self.case["inlet"]["response_s"] = .2
        r = run(self.case,"calorimetry")
        np.testing.assert_allclose(r["probe"]["correction_J"],[1.5,2.5])
        self.assertAlmostEqual(r["total_J"],40/3)
        self._check_signs()

    def test_kink(self):
        self.case["outlet"]["response_s"] = .5
        self.case["outlet"]["csv_text"] = "tick,K\n1,293.15\n2.5,296.15\n3,295.15"
        r = run(self.case,"calorimetry")
        np.testing.assert_allclose(r["probe"]["correction_J"],[1.5,-.25])
        self.case["outlet"]["response_s"] = 200
        with self.assertRaisesRegex(ValueError,"nonpositive"):
            run(self.case,"calorimetry")

    def test_clock_offsets(self):
        self.case.pop("model")
        self.case["times_s"] = [.1,.8,1.9]
        self.case["clock_study"] = dict(source="test",
            samples=[dict(probability=.5,clocks=dict(outlet=dict(offset_s=offset)))
                     for offset in (-.05,.05)])
        data = run(self.case,"calorimetry")
        clock = data["clock_study"]
        # Offset shifts the ramp by 0.1 K either way.
        t = np.array(self.case["times_s"])
        effect = .1*np.diff(t+.5*t*t)
        np.testing.assert_allclose(data["coolant_J"],clock["mean_J"])
        np.testing.assert_allclose(clock["clock_covariance_J2"],np.outer(effect,effect))
        total = np.array(clock["within_covariance_J2"])+clock["clock_covariance_J2"]
        self.assertAlmostEqual(clock["total_std_J"]**2,total.sum())

    def test_clock_drift(self):
        self.case.pop("uncertainty")
        sample = dict(probability=1.,clocks=dict(outlet=dict(drift_ppm=1000)))
        self.case["clock_study"] = dict(source="test",samples=[sample])
        output = run(self.case,"calorimetry")
        clock = output["clock_study"]
        self.assertAlmostEqual(clock["total_mean_J"],output["total_J"]/1.001)
        self.assertEqual(clock["total_std_J"],0)
        sample["clocks"]["outlet"]["offset_s"] = .05
        with self.assertRaisesRegex(ValueError,"clock sample 0.*coverage"):
            run(self.case,"calorimetry")
