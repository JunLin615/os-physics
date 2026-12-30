import unittest

import numpy as np

from benchmarks.base_probe_anisotropy import directional
from benchmarks.base_probe_cross_axes import study
from benchmarks.base_probe_cross_space import study as paired
from benchmarks.base_probe_ritz import assemble
from benchmarks.base_probe_ritz_integrals import analytic


class CrossAxes(unittest.TestCase):
    def test_mixed_degrees_from_quadrature(self):
        # Restrict an independently integrated tensor space without reindexing axes.
        m, k, load = assemble(3)
        d = directional(3, 35.)
        full_read = analytic(3)[3]
        indices = np.arange(len(m)).reshape(3, 6, 4, 4)
        for x, p in ((6, 2), (4, 3)):
            active = indices[:, :x, :p+1, :p+1].ravel()
            block = np.ix_(active, active)
            mass, stiffness, f, read = analytic(p, axial=x)
            np.testing.assert_allclose(mass, m[block], rtol=1e-12, atol=1e-14)
            np.testing.assert_allclose(stiffness, k[block], rtol=1e-12, atol=1e-8)
            np.testing.assert_allclose(f, load[active], rtol=1e-12, atol=1e-14)
            np.testing.assert_array_equal(read, full_read[active])
            np.testing.assert_array_equal(directional(p, 35., axial=x), d[block])

    def test_same_window_and_drive(self):
        data = study(1, 2, 5)
        joint = data["cases"]["both"]
        parts = data["joint_components_m"]
        total = sum(np.array(parts[key]) for key in ("axial", "section", "interaction"))
        np.testing.assert_allclose(total, joint["space_m"], rtol=0., atol=1e-18)
        previous = paired(1, 2, counts=[5])["trials"][0]
        self.assertAlmostEqual(joint["worst_m"], previous["worst_m"], delta=1e-18)
        with self.assertRaisesRegex(ValueError, "splits"):
            study(1, 2, 1, modulus_Pa=0.)
