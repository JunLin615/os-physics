import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Startup(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/support_startup.json").read_text())

    def test_constant_acceleration_with_initial_motion(self):
        # Single free vertex. Consistent mass 20 kg, participation 50 kg,
        # axial stiffness 240000 N/m. Prescribe a common 1 m/s² acceleration.
        case = self.case
        del case["springs"], case["exposure"]
        case.update(stiffness_s=0., observe=[3])
        omega = np.sqrt(12000.)
        errors = []
        for count in (10, 20, 40):
            t = np.linspace(0, .012, count+1)
            case["transient"].update(times_s=t.tolist(), support_m_s2=[[0,0,1]*3]*len(t),
                                     initial_m=[[0,0,0]]*3+[[0,0,2e-6]])
            h = solve(case)["history"]
            ref = (.5*t*t + (2e-6+2.5/omega**2)*np.cos(omega*t)
                   + .001/omega*np.sin(omega*t)-2.5/omega**2)
            actual = np.array(h["displacement_m"])[:, 0, 2]
            errors.append(max(abs(ref-actual)))
            self.assertAlmostEqual(h["acceleration_m_s2"][0][0][2], -1.524)
            self.assertLess(max(map(abs, h["imbalance_J"])), 1e-15)
        for a, b in zip(errors, errors[1:]):
            self.assertTrue(3.9 < a/b < 4.1)

    def test_graded_face_preload_and_asynchronous_motion(self):
        case = self.case
        del case["springs"]
        case["face_springs"] = [dict(nodes=[0,1,2], axis=2, stiffness_N_m3=[1e6, 2e6, 3e6])]
        case["observe"] = [0, 1, 2, 3]
        del case["exposure"]
        case["transient"].update(anchor_m=[0,0,1e-6]*3, times_s=[0,.001,.002,.0035,.004,.005])
        h = solve(case)["history"]
        force = np.array(h["reaction_N"])[:, 2::3]
        np.testing.assert_allclose(force[0], [7/24, 8/24, 9/24])
        x = np.array(h["anchor_m"])[:, 2::3]
        work = np.sum(np.diff(x, axis=0)*.5*(force[1:]+force[:-1]))
        self.assertAlmostEqual(work, h["work_J"][-1], 15)
        self.assertGreater(h["dissipated_J"][-1], 0)
        self.assertLess(max(map(abs, h["imbalance_J"])), 1e-18)
        self.assertLess(max(h["max_residual_N"]), 1e-12)

    def test_sampled_exposure(self):
        h = solve(self.case)["history"]
        z = np.array(h["displacement_m"])[:, :, 2]
        difference = z[:, 0]-z[:, 1]
        self.assertAlmostEqual(h["exposures"][0]["reading_rad"],
                               np.arctan(.5*(difference[:-1]+difference[1:]).mean()), 16)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "spectral"):
            solve(dict(self.case, drive_Hz=[2]))
        self.case["transient"]["anchor_m"] = [1]*9
        with self.assertRaisesRegex(ValueError, "rigid"):
            solve(self.case)

    def test_timed_rigid_rotation(self):
        case = self.case
        del case["springs"]
        case.update(observe=[0, 1, 2, 3])
        # v = 0.1 e_y cross x. The near and far x centroids are .25 and .75.
        case["transient"] = dict(times_s=[0, .01, .015], support_m_s2=[[0]*9]*3,
                                 initial_m_s=[[0, 0, 0], [0, 0, -.1], [0, 0, 0], [.1, 0, 0]])
        case["exposure"] = dict(footprints=[[.75, .25, 0, 0], [.25, .75, 0, 0]],
                                datum_nodes=[0, 1, 2], far_offset_s=.003,
                                windows_s=[[.001, .009, .001, .009]])
        history = solve(case)["history"]
        row = history["exposures"][0]
        self.assertAlmostEqual(row["near_m"], -.025*.005)
        self.assertAlmostEqual(row["far_m"], -.075*.008)
        self.assertAlmostEqual(row["rigid_difference_m"], row["difference_m"])
        self.assertLess(abs(row["residual_difference_m"]), 1.e-16)
        self.assertLess(history["datum"]["fit_rms_m"], 1.e-16)

    def test_quadratic_pulse_work(self):
        from benchmarks.patch_startup import startup
        history = solve(startup(16))["history"]
        row = history["exposures"][0]
        self.assertAlmostEqual(row["difference_m"],
                               row["rigid_difference_m"]+row["residual_difference_m"], 18)
        force, q = np.asarray(history["reaction_N"]), np.asarray(history["anchor_m"])
        work = np.sum(.5*(force[1:]+force[:-1])*np.diff(q, axis=0))
        self.assertAlmostEqual(work, history["work_J"][-1], 18)
        self.assertLess(max(map(abs, history["imbalance_J"])), 1e-16)
