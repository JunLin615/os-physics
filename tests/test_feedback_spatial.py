import unittest

import numpy as np

from benchmarks.feedback_bound import allowance
from benchmarks.feedback_temperature import spatial_range


class Joint(unittest.TestCase):
    def test_both_disks(self):
        row = dict(mean_r=[[1., 0.], [1., 0.]], nominal_r=[2., 0.],
                   gain_imag=[-.1, .2, .2], chord_error=.05)
        result = spatial_range(row, .1)
        half = np.arcsin(.2)+np.arcsin(.05)
        np.testing.assert_allclose(result["shift_range_rad"], [-half, half])
        self.assertIn("unresolved", spatial_range(row, .7))
        self.assertEqual(spatial_range(dict(unresolved="film"), .01), dict(unresolved="film"))

    def test_uniform_film(self):
        vertices = np.array([[0.,0.,0.], [1.,0.,0.], [0.,1.,0.]])
        motion = dict(displacement_m=vertices*0, mid_edges=[[0,1],[1,2],[2,0]],
                      mid_displacement_m=vertices*0)
        layer = dict(n=1.5, thickness_nm=100., dn_dK=.01, expansion_per_K=0.)
        args = (12, 2., 1., None, vertices, [0,1,2], motion, False, np.zeros(3), layer, 600)
        self.assertGreater(allowance(*args), 0)
        # The nominal layer is regular but a real change reaches n=1.
        with self.assertRaisesRegex(ValueError, "index"):
            allowance(*args, temperature_K=[-50]*3)
        with self.assertRaisesRegex(ValueError, "index"):
            allowance(*args, temperature_K=[-26, 26, 0])
