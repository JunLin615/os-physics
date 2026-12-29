import unittest

import numpy as np

from benchmarks.finite_fixture import case, evaluate, scan, _patch


class FiniteFixture(unittest.TestCase):
    def test_windows(self):
        for p in (1,2):
            model = case(plane=p,gap_nm=10)
            pads = model["metadata"]["patches"]
            np.testing.assert_allclose([a["area_m2"] for a in pads],[8e-6]*3+[16e-6])
            np.testing.assert_allclose([a["centroid_m"] for a in pads],
                                       np.array([[1,2,0],[13,2,0],[1,6,0],[19,4,0]])*.001)
            self.assertEqual([a["count"] for a in pads],[2*p*p]*3+[4*p*p])
            structure = model["structure"]
            faces = structure["stops"][0]["faces"]
            with self.assertRaisesRegex(ValueError,"full requested"):
                _patch(np.array(structure["nodes_m"]),faces,[0,0,3,4])

    def test_weak_limit(self):
        for edge in (14,18):
            result = evaluate(edge_mm=edge,stiffness=1e8)
            self.assertAlmostEqual(result["tilt_rad"],result["weak_open_rad"],delta=1e-11)
            self.assertGreater((16-edge)*result["tilt_rad"],0.)

    def test_interior_switch(self):
        rows = scan(.06, intervals=6, gap_nm=10)
        self.assertLess(rows[0]["tilt_rad"],0.)
        self.assertEqual(rows[1]["stop_N"],0.)
        self.assertGreater(rows[1]["tilt_rad"],0.)
        self.assertLess(rows[-1]["tilt_rad"],0.)
        self.assertGreater(rows[-1]["stop_N"],0.)
        result = evaluate(gap_nm=0)
        self.assertLess(abs(result["net_N"]),1e-10)
        np.testing.assert_allclose(result["net_moment_Nm"],0,atol=1e-12)
