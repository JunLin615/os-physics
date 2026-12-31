import unittest

import numpy as np

from os_physics import examples, solve
from os_physics.photonics import beam_face


class BeamFace(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("analysis/beam_face")
        self.grid = self.job["case"]["grid"]

    def test_workflow(self):
        steps = examples.solve("workflow/beam")["steps"]
        fields = steps["beam"]["fields"]
        self.assertEqual(fields["optical"]["optical_audit"]["scope"], "rays")
        np.testing.assert_allclose(fields["mapping"]["centroid_shift_m"], [0]*3)
        out = steps["heat"]["fields"]
        np.testing.assert_allclose(out["surface_exchange"]["z-"]["absorbed_W"], [.1, .3])
        self.assertGreater(out["temperature_K"][1], out["temperature_K"][0])

    def test_common_bin_and_outer_edge(self):
        self.grid["origin_m"] = [0, 0, 0]
        self.grid["shape"] = [1, 1, 1]
        fields = beam_face(**self.job)
        self.assertEqual(fields["mapping"]["patch_indices"], [[0, 0]]*2)
        np.testing.assert_allclose(fields["mapping"]["centroid_shift_m"], [-.00025, .0005, 0])
        out = solve(fields["case"])
        np.testing.assert_allclose(out["surface_exchange"]["z-"]["absorbed_W"], [.4])
        self.assertNotIn("absorption", self.grid["faces"]["z-"])

    def test_misregistration(self):
        for key, value, message in [("origin_m", [0, 0, .001], "plane"),
                                    ("origin_m", [.0001, 0, 0], "outside"),
                                    ("frame", "other", "frame")]:
            with self.assertRaisesRegex(ValueError, message):
                beam_face(**dict(self.job, case=dict(kind="thermal", grid=dict(self.grid, **{key:value}))))
        self.grid["faces"]["z-"]["absorption"] = {}
        with self.assertRaisesRegex(ValueError, "existing absorption"):
            beam_face(**self.job)

    def test_reject_bad_ledger(self):
        self.job["calculation"]["result"]["bands"]["green"]["uncovered_W"] = .01
        with self.assertRaisesRegex(ValueError, "optical band"):
            beam_face(**self.job)
