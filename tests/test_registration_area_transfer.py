import unittest

import numpy as np

from benchmarks.registration_area_transfer import audit, score


class SensorTransfer(unittest.TestCase):
    def test_exact_fit_with_biased_model(self):
        # A response error that is indistinguishable from a gain change
        # on the calibration data. Identity sensitivity on each block.
        reference = np.tile(np.eye(4).reshape(2, 2, 4), (2, 2, 2, 1, 1, 1))
        gains = np.array([.1, .3, .4, .2])
        bias = np.array([.05, -.04, .02, -.03])
        source = reference.copy()
        source[0, :, 0] += bias.reshape(2, 2, 1)
        source[:, 0] += .02
        nominal, corrected = score(source, reference, gains)
        np.testing.assert_allclose(corrected["normalized_corners"], gains-bias)
        self.assertAlmostEqual(corrected["max_abs_nrad"]["total"][0][0], 0.)
        self.assertAlmostEqual(corrected["max_abs_nrad"]["transfer"][0][0], .05)
        self.assertAlmostEqual(nominal["max_abs_nrad"]["placement"][1][1], .02)
        for row in (nominal, corrected):
            signed = row["signed_nrad"]
            combined = sum(np.asarray(signed[k]) for k in ("model", "placement", "calibration"))
            np.testing.assert_allclose(combined, signed["total"], atol=1.e-14)
            np.testing.assert_allclose(signed["weights_only"], -np.tile(
                bias.reshape(2, 2), (2, 2, 1, 1)), atol=1.e-14)

    def test_frozen_across_source_and_reference_changes(self):
        rng = np.random.default_rng(117)
        source, target = rng.normal(size=(2, 2, 2, 2, 2, 2, 4))
        gains = np.array([.1, .3, .4, .2])
        before = score(source, target, gains)
        source[1] += 10.
        target[:, :, 1] -= 7.
        after = score(source, target, gains)
        for old, new in zip(before, after):
            self.assertEqual(old["normalized_corners"], new["normalized_corners"])
            delta = np.asarray(new["signed_nrad"]["total"])-old["signed_nrad"]["total"]
            expected = np.array([[0., 7.], [10., 17.]])
            np.testing.assert_allclose(delta, np.broadcast_to(expected[:, :, None, None], delta.shape))

    def test_invalid_resolution(self):
        for args in (dict(steps=5), dict(levels=[1, 1]), dict(levels=[1.2, 2]), dict(levels=[])):
            with self.assertRaises(ValueError):
                audit(**args)
