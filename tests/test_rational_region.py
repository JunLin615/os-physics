import unittest
import numpy as np

from benchmarks.thermal_regions import source
from os_physics import mesh, solve, thermal_overlap
from os_physics._rational_overlay import region


class RationalRegion(unittest.TestCase):
    def test_hidden_variance(self):
        for sign in (1, -1):
            row = solve(dict(source(sign), rational_clip=True))["thermal_regions"]["inner"]
            self.assertEqual(row["rise_K"], 10+sign*4.75)
            self.assertAlmostEqual(row["variance_K2"], 15/16)
            self.assertEqual(row["coverage_error"], 0)
            self.assertGreater(row["rational_pieces"], 0)

    def test_mirrored_crossing(self):
        box = dict(size_m=[1., 1., 1.], frame="plate")
        a = mesh.solve([2, 1, 1], **box, mirror_axes="x")
        b = mesh.solve([1, 1, 1], **box)
        values = np.asarray(a["nodes_m"]) @ [1., 2., 4.]
        regions = dict(full=dict(cell=0, barycentric=np.eye(4).tolist()))
        result = thermal_overlap.solve(a, b, values+2**40, 1., thermal_regions=regions,
                                       rational_clip=True)
        row = result["thermal_regions"]["full"]
        f = np.asarray(b["nodes_m"])[b["tetrahedra"][0]] @ [1., 2., 4.]
        self.assertEqual(row["rise_K"], 2**40+f.mean())
        self.assertEqual(row["variance_K2"], sum((f-f.mean())**2)/20)
        self.assertGreater(row["rational_pieces"], 1)

    def test_missing_and_duplicate(self):
        xyz = np.array([[0., 0., 0.], *np.eye(3)])
        for indices in ([], [0, 0]):
            with self.assertRaises(ArithmeticError):
                region(np.eye(4), xyz, indices, [xyz], [range(4)], np.ones(4))

    def test_nonzero_variance_underflow(self):
        xyz = np.array([[0., 0., 0.], *np.eye(3)])
        with self.assertRaisesRegex(ArithmeticError, "variance"):
            region(np.eye(4), xyz, [0], [xyz], [range(4)], np.array([1e-200, 0., 0., 0.]))
