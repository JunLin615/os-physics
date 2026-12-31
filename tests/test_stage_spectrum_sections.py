"""Free-body checks for sampled modal and driven section loads."""
import unittest

import numpy as np

from os_physics import solve
from test_stage_sections import segmented,wrench


def spectrum_case():
    case = segmented(2)
    del case["harmonic"]
    drive = dict(frequency_Hz=17.,real_N_Nm=[[0.]*6]*2+[[0.,0.,1.,0.,0.,0.]])
    case["motion"] = dict(times_s=[0.,.01],velocity_m_s=[[0.]*3]*2,max_step_s=.001,
                          spectrum=dict(drives=[drive]))
    case["travel_m"] = [[0.]*3]*2
    return case


def spectrum(job):
    return solve(job)["motion"]["samples"][0]["spectrum"]


class Sections(unittest.TestCase):
    def test_modes(self):
        spec = spectrum(spectrum_case())
        self.assertEqual(spec["unresolved"],[])
        for frequency,shape,row in zip(spec["frequency_Hz"],spec["modes"],
                                       spec["mode_sections"],strict=True):
            accel = -(2*np.pi*frequency)**2*np.array(shape[-1])
            expected = np.array([3,3,3,1,1,1])*accel
            np.testing.assert_allclose(wrench(row,"tip",2),expected,atol=2e-10)
            np.testing.assert_allclose(wrench(row,"tip",0),wrench(row,"station1",2),atol=2e-10)

    def test_complex_drive(self):
        job = spectrum_case()
        # Steady gravity and a tapered dead load affect the nominal solve only.
        job["gravity_m_s2"][0] = 1.
        job["stages"][-1]["beam"]["load_N_m"] = [[0.,1.,0.],[0.,2.,0.]]
        drive, = job["motion"]["spectrum"]["drives"]
        drive.update(imag_N_Nm=[[0.]*6]*2+[[.2,0.,0.,.1,.4,.3]],
                     base_m_s2=[.2,0.,0.],angular_rad_s2=[.5,0.,.1],pivot_m=[.2,.1,.5])
        h, = spectrum(job)["harmonic"]
        for part in ("real","imag"):
            acc = np.array(h[f"absolute_{part}_m_s2_rad_s2"][-1])
            expected = np.array([3,3,3,1,1,1])*acc-drive[part+"_N_Nm"][-1]
            np.testing.assert_allclose(wrench(h[part],"tip",2),expected,atol=2e-10)
            np.testing.assert_allclose(wrench(h[part],"station1",2),
                                       wrench(h[part],"tip",0),atol=2e-10)

    def test_snapshot(self):
        expected, = solve(segmented(2))["positions"][0]["harmonic"]
        response, = spectrum(spectrum_case())["harmonic"]
        for part in ("real","imag"):
            for name in ("station1","tip"):
                for k in range(3):
                    np.testing.assert_allclose(wrench(response[part],name,k),
                                               wrench(expected[part],name,k),atol=2e-10)

    def test_selection(self):
        job = spectrum_case()
        del job["stages"][1]["beam"]["cuts_m"]
        h, = spectrum(job)["harmonic"]
        self.assertEqual(set(h["real"]["beams"]),{"tip"})
        del job["stages"][2]["beam"]["cuts_m"]
        result = spectrum(job)
        self.assertNotIn("mode_sections",result)
        self.assertNotIn("real",result["harmonic"][0])

    def test_free_modes(self):
        job = spectrum_case()
        for pad in job["stages"][0]["pads"].values():
            pad["gap_z_m"] = 0.
        job["gravity_m_s2"][2] = -.01
        job["motion"]["initial"] = dict(pose_m_rad=[[0.,0.,.01,0.,0.,0.]]*3,
                                       velocity_m_rad_s=[[0.]*6]*3)
        spec = spectrum(job)
        self.assertEqual(len(spec["unresolved"]),3)
        self.assertEqual(spec["unresolved"],[i for i,r in enumerate(spec["mode_sections"])
                                             if r is None])
