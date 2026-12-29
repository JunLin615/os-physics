import unittest

import numpy as np
from scipy.stats import norm

from benchmarks.probe_union import case
from os_physics.probe_resets import event_coverage


class Union(unittest.TestCase):
    def test_contrast(self):
        # One standard normal difference with two overlapping acceptance intervals.
        request = dict(expected_K=[0]*3, times_s=[0,1,2], model_times_s=[0,1,2],
                       library_K=[[0]*3, [0,1,0]], scenarios=[dict(delay_s=0, resets_s=[2])],
                       covariance_K2=np.eye(3)/2, holdout=[False,True,True],
                       runs=12000, seed=22, coverage=.8)
        r = event_coverage(**request)
        z = norm.ppf(.9)
        p = norm.cdf(1+z)-norm.cdf(1-z)
        np.testing.assert_allclose(r['scenarios'][0]['probability'], [.8,p])
        union = r['supported_union']
        self.assertAlmostEqual(union['probability'], norm.cdf(1+z)-.1, delta=.015)
        self.assertAlmostEqual(union['multiple']/12000, .9-norm.cdf(1-z), delta=.015)
        request['scenarios'] *= 2
        self.assertEqual(event_coverage(**request)['supported_union']['accepted'], union['accepted'])

    def test_missing_and_saturated(self):
        data = dict(case(), runs=30)
        data['scenarios'] = data['scenarios'][-1:]
        self.assertIsNone(event_coverage(**data)['supported_union'])
        data['scenarios'].append(dict(delay_s=0, resets_s=[1,2,3,4]))
        result = event_coverage(**data)
        self.assertEqual(result['supported_union']['accepted'], 30)
        self.assertEqual(result['scenarios'][1]['dof'], 0)
        with self.assertRaises(ValueError):
            event_coverage(**dict(data, runs=False))

    def test_wrong_noise(self):
        data = case()
        actual = np.asarray(data["covariance_K2"])*4
        result = event_coverage(**data, actual_K2=actual)
        from scipy.stats import chi2, ncx2
        row = result["scenarios"][1]
        p = ncx2.cdf(chi2.ppf(.95,3)/4,3,3.127741935483879/4)
        self.assertAlmostEqual(row["marginals"][0]["lower"],p,9)
        self.assertAlmostEqual(row["accepted"][0]/data["runs"],p,delta=.015)
