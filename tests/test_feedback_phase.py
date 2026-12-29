import unittest

from benchmarks.feedback_phase import audit, reflection


def probe():
    # At a quarter wave the input admittance in air equals n squared.
    layer = dict(n=2., thickness_nm=75., expansion_per_K=0., dn_dK=0.)
    surface = dict(frame="bench", temperature_K=[300., 300.], covered_indices=[1,0],
                   uncovered_indices=[], displacement_m=[[0,0,75e-9], [0,0,0]])
    query = dict(task="thermo", wavelength_nm=600., angle_deg=0., polarization="s",
                 points_m=[[0,0,0],[1,0,0]], surface=surface, reference_K=300.,
                 stack=dict(layers=[layer], substrate_n=1))
    samples = [dict(response=dict(r=[-.6,0]), reference_r=value)
               for value in ([-.6,0], [0,-.6])]
    return dict(query=query, response=dict(result=dict(samples=samples)))


class Phase(unittest.TestCase):
    def test_reference_plane(self):
        call = probe()
        self.assertLess(audit(call)["max_complex_error"], 1e-14)
        call["response"]["result"]["samples"][1]["reference_r"][1] = .6
        self.assertAlmostEqual(audit(call)["max_complex_error"], 1.2)

    def test_thermal_law(self):
        call = probe()
        layer = call["query"]["stack"]["layers"][0]
        layer.update(n=1.75, dn_dK=.01, thickness_nm=60., expansion_per_K=.01)
        call["query"]["surface"]["temperature_K"] = [325.,325.]
        result = audit(call)
        self.assertLess(result["max_complex_error"], 1e-14)
        self.assertGreater(abs(result["samples"][0]["material_rad"]), .1)

    def test_limits(self):
        self.assertLess(abs(reflection(2., 150., 600.)), 1e-14)
        call = probe()
        call["query"]["stack"]["layers"][0]["thickness_nm"] = 150.
        with self.assertRaisesRegex(ValueError, "null"):
            audit(call)
        call["query"]["angle_deg"] = 5.
        with self.assertRaisesRegex(ValueError, "normal"):
            audit(call)
