import unittest

import numpy as np

from benchmarks.shoe_partner_temperature import clipped, exchange, thermal
from os_physics import mesh
from benchmarks.shoe_partner_variable import compare


class PressureHeating(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        grid = mesh.solve([1, 1, 1], [.02, .01, .01], "shoe")
        nodes = np.unique(grid["faces"]["x+"])
        yz = np.array(grid["nodes_m"])[nodes, 1:]
        shoe = np.column_stack([np.ones(4)*1e-6, yz])
        cls.rows = [dict(shape=[1]*3, nodes=nodes.tolist(),
                         local_faces=[[0, 1, 3], [0, 3, 2]], yz_m=yz.tolist(), mu=.2,
                         force_N=[0., 0., 0.], partner=dict(
                             shoe_xyz_m=shoe, platen_xyz_m=shoe+[-1e-6, shift, 0.],
                             resident=dict(level=0, reentry="reset", steps=1),
                             kn_Pa_m=1e12, kt_Pa_m=1e12, clipped=dict(reference_m2=1e-4)))
                    for shift in (0., .002)]

    def test_translating_square(self):
        H = exchange(self.rows)
        # 100 N falling linearly to 80 N, across disappearing overlap.
        self.assertAlmostEqual(H[:4,:4].sum(), 90.)
        F = clipped(self.rows, order=4)
        self.assertAlmostEqual(F[:4,:4].sum(), 90.)
        np.testing.assert_allclose(F.sum(axis=1), 0., atol=1e-12)
        self.assertGreaterEqual(np.linalg.eigvalsh(F)[0], -1e-12)
        # Force is 100*(1-.2t), shoe moment is .5*(1-(.2t)**2) N m.
        yz = np.array(self.rows[0]["yz_m"])
        self.assertAlmostEqual(yz[:, 0] @ F[:4, :4].sum(axis=1), .5*(1-.04/3))
        np.testing.assert_allclose(H.sum(axis=1), 0., atol=1e-12)
        np.testing.assert_allclose(H, H.T, atol=1e-12)
        self.assertGreaterEqual(np.linalg.eigvalsh(H)[0], -1e-12)

    def test_subintervals(self):
        first = clipped(self.rows, interval=(0., .5))
        last = clipped(self.rows, interval=(.5, 1.))
        self.assertAlmostEqual(first[:4,:4].sum(), 95.)
        self.assertAlmostEqual(last[:4,:4].sum(), 85.)
        np.testing.assert_allclose((first+last)/2, clipped(self.rows), atol=1e-12)
        r = compare(self.rows, 2)
        self.assertLess(r["max_nodal_source_change_J"], 1e-15)
        for case in r["cases"].values():
            self.assertLess(case["max_residual_J"], 1e-15)
        self.assertGreater(abs(r["cases"]["heat"]["shoe_out_J"]
                               -r["cases"]["fixed"]["shoe_out_J"]), 1e-10)
        with self.assertRaises(ValueError):
            clipped(self.rows, interval=(.5, .5))

    def test_local_balance(self):
        leg, = thermal(self.rows, share=0.)
        self.assertGreater(leg["work_J"], 0.)
        self.assertLess(leg["unresolved_cap_N"], 1e-12)
        # A +y stroke leaves less plate exposure near large reference y.
        source = np.array(leg["friction_J"][8:])
        mean = source @ leg["platen_yz_m"]/leg["work_J"]
        self.assertLess(mean[0], .0048)
        self.assertAlmostEqual(mean[1], .005, delta=1e-6)
        self.assertAlmostEqual(sum(leg["storage_J"]), leg["work_J"])
        self.assertAlmostEqual(sum(leg["exchange_out_J"]), 0.)
        self.assertLess(sum(leg["exchange_out_J"][:8]), 0.)
        np.testing.assert_allclose(leg["residual_J"], 0., atol=1e-15)
