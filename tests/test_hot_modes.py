import json
from importlib.resources import files
import unittest

import numpy as np
from os_physics import hot_modes


class HotModes(unittest.TestCase):
    def setUp(self):
        self.job = json.loads(files("os_physics.study_inputs").joinpath("hot_modes.json").read_text())

    def test_two_mass(self):
        r = hot_modes.solve(**self.job)
        s = r["states"][0]
        np.testing.assert_allclose(s["frequency_Hz"], np.sqrt([1000, 2000])/(2*np.pi))
        self.assertAlmostEqual(abs(s["modal_damping_per_s"][0][1]), 1)
        # At y=.2 the angular acceleration produces -.4 along x.
        w = 10*np.pi
        a, b, d = 1500-w*w+5j*w, -500-2j*w, 1500-w*w+3j*w
        ref = np.array([d-.4*b, .4*a-b])/(a*d-b*b)
        np.testing.assert_allclose(s["relative_real_m"]+1j*np.array(s["relative_imag_m"]), ref)
        np.testing.assert_allclose(s["inertial_real_m"], ref.real+[0, .4/w**2])
        self.assertAlmostEqual(sum(s["loss_W"]), s["input_W"])
        self.assertAlmostEqual(r["steps"][0]["thermal"]["stored_J"], 1+s["input_W"])
        self.assertLess(r["states"][1]["frequency_Hz"][0], s["frequency_Hz"][0])
        self.assertGreater(r["states"][1]["damping_N_s_m"][2], 2)

    def test_transient_work(self):
        self.job.pop("harmonic")
        self.job.update(times_s=[0,.01,.03], transient=dict(initial_m_s=[1.,0.],
                        angular_rad_s2=[[0,0,x] for x in [0.,3.,0.]]))
        r = hot_modes.solve(**self.job)
        for i, step in enumerate(r["steps"]):
            a, b = r["states"][i:i+2]
            self.assertAlmostEqual(b["energy_J"]-a["energy_J"],
                step["drive_J"]+step["stiffness_work_J"]-sum(step["loss_J"]))
            self.assertLess(step["stiffness_work_J"], 0.)
            self.assertAlmostEqual(step["thermal"]["stored_J"], b["time_s"]-a["time_s"]+sum(step["loss_J"]))
        s = r["states"][1]
        self.assertAlmostEqual(s["inertial_m"][1]-s["relative_m"][1], -.2*3*.01**2/6)

    def test_free_decay(self):
        # Common motion of identical masses, no extension in the connector.
        self.job.pop("harmonic")
        self.job["elements"][0].update(stiffness_N_m=1000., damping_N_s_m=1.)
        self.job["network"]["fixed_K"] = {"0":300., "1":300.}
        self.job.update(times_s=np.linspace(0,.05,101), transient=dict(initial_m_s=[1.,1.]))
        r = hot_modes.solve(**self.job)
        w = np.sqrt(1000-.25)
        ref = np.exp(-.025)*np.sin(w*.05)/w
        coarse = abs(r["states"][-1]["relative_m"][0]-ref)
        self.job.update(times_s=np.linspace(0,.05,201))
        fine = hot_modes.solve(**self.job)["states"][-1]["relative_m"]
        self.assertLess(abs(fine[0]-ref), coarse/3)
        np.testing.assert_allclose(fine, [ref, ref], atol=5e-8)

    def test_guardrails(self):
        self.job["elements"][0]["heat_fractions"] = [.6,.6]
        with self.assertRaisesRegex(ValueError, "heat_fractions"):
            hot_modes.solve(**self.job)
        self.job["elements"][0]["heat_fractions"] = [0.,0.]
        self.job["network"]["power_W"] = [100,0]
        with self.assertRaisesRegex(ValueError, "extrapolation"):
            hot_modes.solve(**self.job)
