import unittest

import numpy as np

from os_physics import examples, photonics, workflow


class SpectralPulse(unittest.TestCase):
    def test_matrix_and_exchange(self):
        fields = examples.solve("workflow/spectral_pulse")["steps"]["mount"]["fields"]
        jobs = photonics.stack_requests(fields["case"])
        self.assertEqual([(r["polarization"], r["wavelength_nm"])
                          for job in jobs for r in job["request"]["rays"]],
                         [("s", 532), ("p", 633)]*2)
        for row in fields["vibration"]["transient"][1:]:
            hits = row["heat"]["projections"]["scan"]["hits"]
            self.assertEqual([h["band"] for h in hits], ["green", "red"])
            red = hits[1]["stack"]
            # Characteristic matrix acting on tangential fields.
            theta = np.deg2rad(red["angle_deg"])
            q0 = 1/np.cos(theta)
            qs = 1.51**2/np.sqrt(1.51**2-np.sin(theta)**2)
            E, H = 1, qs
            for layer in reversed(red["layers"]):
                n = complex(*layer["n"])
                kz = np.sqrt(n**2-np.sin(theta)**2)
                q = n**2/kz
                phase = 2*np.pi*kz*layer["thickness_nm"]/633
                c, s = np.cos(phase), -1j*np.sin(phase)
                E, H = c*E+s*H/q, s*q*E+c*H
            R = abs((q0*E-H)/(q0*E+H))**2
            T = qs/q0*abs(2*q0/(q0*E+H))**2
            self.assertAlmostEqual(red["reflected_W"], .25*R, places=13)
            self.assertAlmostEqual(red["transmitted_W"], .25*T, places=13)
            self.assertAlmostEqual(hits[1]["target_W"], .25*(1-R-T), places=13)

    def test_missing_band(self):
        flow = examples.load("workflow/spectral_pulse")
        del flow["inputs"]["assembly"]["retrace"]["stacks"]["scan"]["by_band"]["red"]
        with self.assertRaisesRegex(ValueError, "by_band"):
            workflow.solve(**flow)
