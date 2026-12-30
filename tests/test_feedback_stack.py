import unittest

import numpy as np

from benchmarks.feedback_stack import power, reference, setup


class Stack(unittest.TestCase):
    def test_brewster_and_bare(self):
        _, beam, _ = setup(0., 1)
        stack = dict(substrate_n=1.5, layers=[])
        s, p = beam["rays"]
        np.testing.assert_allclose(power(s, stack, 0, [], []), [.01, .24, 0], atol=1e-15)
        p["angle_deg"] = float(np.degrees(np.arctan(1.5)))
        np.testing.assert_allclose(power(p, stack, 0, [], []), [0, .75, 0], atol=1e-15)

    def test_split_absorber(self):
        _, beam, law = setup(57., 1)
        one, = beam["stack"]["layers"]
        split = dict(beam["stack"], layers=[dict(one, thickness_nm=d) for d in (20, 60)])
        for ray in beam["rays"]:
            def check(stack, n):
                return power(ray, stack, 22., law["dn_per_K"]*n, law["dk_per_K"]*n)
            np.testing.assert_allclose(check(split, 2), check(beam["stack"], 1), atol=1e-15)

    def test_thermal_balance(self):
        _, beam, law = setup(45., 2)
        t = reference(beam, law)
        self.assertGreater(t[1], t[0])
        law.update(dn_per_K=[0, 0], dk_per_K=[0, 0])
        cold = reference(beam, law)
        self.assertGreater(t[1]-cold[1], 4.)
        law["range_K"] = [295., 310.]
        with self.assertRaisesRegex(ValueError, "range"):
            reference(beam, law)
