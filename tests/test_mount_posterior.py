import unittest
import numpy as np
from os_physics.mount_posterior import condition


def level(x):
    def design(a):
        g = dict(window_s=[0,1])
        if a is not None:
            g.update(delta_rad=[a,0],error_rad=a)
        bad = a is not None and a>1
        return dict(exposures=[g],failed=bad,unconfirmed=bad or a is None,
                    settling=dict(confirmed_s=0 if not bad and a is not None else None,
                                  possible_s=None if bad else 0))
    return dict(limit_rad=1,target_rad=[0,0],reference_index=None,risk=dict(A=[],B=[]),
        draws=[dict(probability=.5,designs=dict(A=design(x),B=design(1))),
               dict(probability=.5,designs=dict(A=design(0),B=design(None)))])


class Risk(unittest.TestCase):
    def test_joint(self):
        data = dict(source="synthetic",level_prior=dict(a=.25,b=.75),
                    observations=[dict(design="A",window=0,delta_rad=[0,0])],
                    covariance_rad2=[[1,.5],[.5,1]])
        r = condition(dict(a=level(2),b=level(0)),**data)
        # inverse covariance entry 4/3, so likelihood ratio exp(-8/3)
        f = np.exp(-8/3)
        z = 7+f
        np.testing.assert_allclose(r["risk"]["A"],f/z)
        np.testing.assert_allclose(r["risk"]["B"],[0,4/z])
        self.assertAlmostEqual(r["unknown_share"],4/z)
        self.assertAlmostEqual(r["minimum_peak_share"]["A"],3/z)
        np.testing.assert_allclose(r["settled_by"]["B"][0]["probability"],[(3+f)/z,1])
        self.assertEqual(r["robust_minimum_risk"],[])
        data["observations"][0]["design"] = "B"
        with self.assertRaisesRegex(ValueError,"missing"):
            condition(dict(a=level(2),b=level(0)),**data)
