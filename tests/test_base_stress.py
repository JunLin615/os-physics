"""Selected elastic stress histories for dense and sparse base motion."""
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.base_response import history, sparse_history


class Stress(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/base_pulse.json").read_text())

    def test_step(self):
        t = np.array([0., .002, .01, .02])
        self.case.update(times_s=t, base_m_s2=[[1., -2., 3.]]*len(t),
                         mass_per_s=0., stiffness_s=0.)
        out = history(**self.case, stress_cells=[0])["cell_stress"]
        # Each tip coordinate obeys u'' + w² u = -2.5 a_base.
        w = np.sqrt([4000., 4000., 12000.])
        x, y, z = ((np.cos(t[:, None]*w)-1)*2.5*[1., -2., 3.]/w**2).T
        expected = 480000*np.stack([z, z, 3*z, 0*z, y, x], axis=1)
        vm = 480000*np.sqrt(4*z*z+3*(x*x+y*y))
        np.testing.assert_allclose(np.array(out["stress_Pa"])[:, 0], expected, atol=1e-11)
        np.testing.assert_allclose(np.array(out["von_mises_Pa"])[:, 0], vm, atol=1e-11)
        np.testing.assert_allclose(out["sampled_peak_Pa"], [max(vm)])
        self.assertEqual(out["sampled_peak_time_s"], [t[vm.argmax()]])

    def test_sparse_before_selection(self):
        # Observe only a fixed node. Stress still includes the moving apex.
        out = sparse_history(**self.case, observe=[0], stress_cells=[0])
        self.assertEqual(out["observe"], [0])
        all_nodes = sparse_history(**self.case, observe=[0, 1, 2, 3])
        self.assertNotIn("cell_stress", all_nodes)
        z = np.array(all_nodes["relative_m"])[:, 3, 2]
        np.testing.assert_allclose(np.array(out["cell_stress"]["von_mises_Pa"])[:, 0],
                                   960000*abs(z))

    def test_selection(self):
        s = self.case["structure"]
        s["nodes_m"].append([.2, .3, .1])
        s["tetrahedra"] = [[0, 1, 2, 4], [0, 1, 3, 4], [1, 2, 3, 4], [0, 2, 3, 4]]
        s["material_ids"] = [0]*4
        fields = history(**self.case, stress_cells=[3, 0])["cell_stress"]
        self.assertEqual(fields["cells"], [3, 0])
        self.assertEqual(fields["tetrahedra"], [s["tetrahedra"][3], s["tetrahedra"][0]])
        self.assertEqual(fields["components"], ["xx", "yy", "zz", "xy", "yz", "zx"])
        for selection in ([], [4], [1, 1], [1.5]):
            with self.assertRaisesRegex(ValueError, "stress_cells"):
                history(**self.case, stress_cells=selection)
