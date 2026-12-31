import unittest

import numpy as np

from os_physics import examples
from os_physics._mount_heat import _opening_path
from os_physics.project import run


class MotionEnergy(unittest.TestCase):
    def test_opening(self):
        # Yield drops linearly 2 -> 0 in the first quarter step.
        # A tangential movement 1 m there adds to 2 m elastic recovery.
        previous = dict(effective_gap_m=[-1.], pressure_Pa=[2.], shear_Pa=[[-2.,0.,0.]])
        law = (None, None, None, None, np.array([[6.,0.,0.]]), np.array([3.]))
        _, stroke, work = _opening_path(previous, law, np.zeros((1,3)), np.array([.5]),
                                        np.ones((3,1)), 8)
        self.assertAlmostEqual(stroke[0], 3.)
        self.assertAlmostEqual(work[0], 1.5)

    def test_combined(self):
        job = examples.load("analysis/mount_modes")
        vibration = job["vibration"]
        vibration["geometric_stiffness"] = True
        pulse = vibration["transient"]
        pulse.update(event_step_s=1e-7, update_geometric=True, heat=dict(
            friction_heat_to_faces=[.3], opening_substeps=32, damping_fraction=.8))
        report = run(job, "import_contact")["vibration"]
        q = report["pulse_heat"]
        self.assertGreater(q["opening_J"], 0.)
        self.assertLess(q["opening_J"], q["friction_J"])
        self.assertAlmostEqual(q["input_J"], q["friction_J"]+q["damping_J"]+20e-6, places=15)
        self.assertAlmostEqual(q["input_J"], q["stored_J"], places=12)
        rows = report["transient"]
        for a, b in zip(rows, rows[1:]):
            drag = .5*(np.array(a["drag_N"])+b["drag_N"])
            dx = np.array(b["relative_m"])-a["relative_m"]
            self.assertAlmostEqual(-.8*np.sum(drag*dx), b["heat"]["damping_J"], places=16)
            self.assertGreaterEqual(min(b["heat"]["damping_nodal_J"]), 0.)
        for row, obs in zip(rows, report["observations"]["optic"]["history"], strict=True):
            self.assertEqual(obs["thermal_time_s"], 3+row["time_s"])
        pulse["update_geometric"] = False
        frozen = run(job, "import_contact")["vibration"]["transient"]
        self.assertEqual(rows[1]["relative_m"], frozen[1]["relative_m"])
        self.assertNotEqual(rows[2]["relative_m"], frozen[2]["relative_m"])
