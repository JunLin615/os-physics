import unittest

from os_physics import examples


class JointRisk(unittest.TestCase):
    def test_paired(self):
        result = examples.solve("workflow/periodic_risk")["steps"]["risk"]["fields"]
        alternative = result["comparison"]
        for effect in alternative["effects"]:
            self.assertEqual(effect["exceed_a"], 1.)
            self.assertEqual(effect["exceed_b"], .2)
            self.assertEqual(effect["recovered"], .8)
        for a, b in zip(result["samples"], alternative["samples"], strict=True):
            self.assertEqual(a[:-5], b[:-5])
            self.assertLess(b[-2], .05)
            self.assertEqual(b[-5], int(b[-3] > .065))
            self.assertEqual(b[-1], 1.)
