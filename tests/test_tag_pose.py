import unittest

import numpy as np

from os_physics import examples
from os_physics._tag_pose import observe
from os_physics.project import run


class TagPose(unittest.TestCase):
    def test_moving_datum(self):
        data = examples.solve("analysis/tie_pulse")
        optic = data["observations"]["optic"]
        self.assertEqual(optic["frame"], "bench")
        np.testing.assert_array_equal(np.asarray(optic["nodes"])[optic["triangles"]],
                                      data["case"]["patches"][0]["faces"])
        for i, row in enumerate(optic["history"]):
            self.assertEqual(row["index"], i)
            self.assertEqual(row["time_s"], [1,3,10][i])
            step = data["result"]["history"][i]
            np.testing.assert_array_equal(row["temperature_K"],
                                          np.asarray(step["temperature_K"])[optic["nodes"]])
            # Two adjacent springs out of three separate the marked face from the datum.
            closure = -step["structure"]["ties"][0]["separation_change_m"]
            np.testing.assert_allclose(row["relative"]["translation_m"], [2*closure/3,0,0], atol=1e-14)

    def test_area_fit(self):
        # Unequally split unit square, second square as a rotating datum.
        plane = np.array([[0.,0,0],[.1,0,0],[1,0,0],[1,1,0],[0,1,0]])
        xyz = np.vstack((plane, plane+[0,0,1]))
        faces = np.array([[0,1,4],[4,1,3],[1,2,3]])
        surfaces = {("a","top"):faces, ("b","base"):faces+5}
        r = np.array([[0.,-1,0],[1,0,0],[0,0,1]])
        residual = (plane-[.5,.5,0])*1e-4
        y = xyz @ r.T+[.1,.2,.3]
        y[:5] += (residual+[.01,0,0]) @ r.T
        data = dict(frame="test", history=[dict(structure=dict(displacement_m=y-xyz))])
        spec = dict(top=dict(face=["a","top"], datum=["b","base"]))
        data["history"][0]["temperature_K"] = 300 + xyz[:, 0]
        row = observe(xyz, surfaces, data, spec)["top"]["history"][0]
        self.assertAlmostEqual(row["area_mean_K"], 300.5)
        np.testing.assert_allclose(row["relative"]["translation_m"], [.01,0,0], atol=1e-14)
        np.testing.assert_allclose(row["relative"]["rotation"], np.eye(3), atol=1e-14)
        np.testing.assert_allclose(row["residual_m"], residual, atol=1e-14)
        self.assertAlmostEqual(row["rms_m"]*1e4, 1/np.sqrt(6))
        restored = (plane+row["residual_m"]) @ np.array(row["rotation"]).T+row["translation_m"]
        np.testing.assert_allclose(restored, y[:5], atol=1e-14)
        self.assertNotIn("time_s", row)

    def test_missing_datum(self):
        job = examples.load("analysis/import_contact")
        job["observations"] = dict(sensor=dict(face=["hot","joint"], datum=["cold","absent"]))
        with self.assertRaisesRegex(ValueError, "named"):
            run(job, "import_contact")
