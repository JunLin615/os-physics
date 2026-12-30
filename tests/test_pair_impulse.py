import json
from pathlib import Path
import unittest

from os_physics import solve


class PairImpulse(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/pair_impulse.json").read_text())

    def test_reversal(self):
        r = solve(self.case)
        self.assertEqual(r["above_s"], [1., 1.])
        self.assertLessEqual(r["above_Pa_s"][0], 500.)
        self.assertGreaterEqual(r["above_Pa_s"][1], 500.)
        self.assertAlmostEqual(r["above_Pa_s"][1], 500.)

    def test_grazing(self):
        # An isolated equality at the midpoint does not reduce duration.
        self.case.update(point_reference_yz_m=[.375, 0.], pair_limit_m=.125)
        self.assertEqual(solve(self.case)["above_s"], [2., 2.])
        self.case.update(point_xyz_m=[[1., .375, .125]]*2)
        self.assertEqual(solve(self.case)["above_s"], [0., 0.])

    def test_shared_edge_and_exit(self):
        self.case.update(faces=[[0, 1, 2], [1, 3, 2]], point_reference_yz_m=[0., 0.])
        self.case["platen_reference_yz_m"].append([1, 1])
        for x in self.case["platen_xyz_m"]:
            x.append([0, 1, 1])
        self.case["point_xyz_m"] = [[1., 0., 1.], [1., 2., -1.]]
        a, b = solve(self.case)["above_s"]
        self.assertLessEqual(a, 1.)
        self.assertGreaterEqual(b, 1.)
        self.assertLess(b-a, .001)

    def test_reversed_face(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case, faces=[[0, 2, 1]]))

    def test_changing_area(self):
        # At y=.5, platen material coordinate is .5/(1+t), normal
        # penetration is the same quantity. Threshold 1/3 at t=.5.
        import math
        self.case["platen_xyz_m"][0][1] = [-1, 1, 0]
        self.case["platen_xyz_m"][1][1] = [-1, 2, 0]
        self.case.update(point_xyz_m=[[0, .5, 0]]*2, duration_s=1, kn_Pa_m=1,
                         point_reference_yz_m=[0., 0.], pair_limit_m=1/3)
        r = solve(self.case)
        a, b = r["above_s"]
        self.assertLessEqual(a, .5)
        self.assertGreaterEqual(b, .5)
        self.assertLess(b-a, .001)
        x, y = r["above_Pa_s"]
        self.assertLess(x, .5*math.log(1.5))
        self.assertGreater(y, .5*math.log(1.5))
