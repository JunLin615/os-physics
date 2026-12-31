import unittest
import numpy as np

from os_physics import examples, instrument, solve


def plate():
    case = examples.load("lens_clamp")
    case.pop("stress_optic")
    case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=0,
                gravity_m_s2=[0.,0.,0.], refraction=dict(
                    source="synthetic", index=1.5, reflections=True, return_plane_z_m=-.001,
                    return_orders=2, transmission_plane_z_m=.01, external_mirror=True,
                    origins_m=[[.002,.001,-.001]], directions=[[0,0,1]],
                    path_optic=dict(wavelength_m=500e-9, coefficient_per_Pa=0.,
                                    max_difference_Pa=1.e6)))
    return case


class Reentry(unittest.TestCase):
    def test_plate_series(self):
        case = plate()
        for cycles in (30000., 30000.5):
            case["refraction"]["path_optic"]["wavelength_m"] = 3*case["thickness_m"]/cycles
            ref = solve(case)["refraction"]
            data = ref["displaced"][0]
            self.assertEqual(len(data["reentries"]), 3)
            for i, visit in enumerate(data["reentries"]):
                self.assertEqual([h["patch"] for h in visit["hits"]], ["front","back"])
                for j, row in enumerate(visit["upstream"]):
                    self.assertAlmostEqual(row["real"][0][0], -.96**2*.04**(i+j), places=14)
                    self.assertAlmostEqual(row["optical_path_m"], .027+.015*(i+j))
                emitted = sum(r["unpolarized_fraction"] for r in visit["upstream"]+visit["downstream"])
                self.assertAlmostEqual(emitted, visit["unpolarized_fraction"]*(1-.96*.04**5), places=13)
            out = instrument.lens_reentries(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
            self.assertEqual(out["reentry_indices"], [[i,j] for i in range(3) for j in range(3)])
            z = 1 if cycles == 30000 else -1
            self.assertAlmostEqual(out["incident_W"], (.96*(1+.04*z+.04**2))**4, places=13)
            self.assertAlmostEqual(out["incoherent_W"], (.96**2*(1+.04**2+.04**4))**2)
            self.assertAlmostEqual(out["jones_xyz"][0][0], -1.)

    def test_walkoff(self):
        case = plate()
        case["refraction"].update(directions=[[.1,0.,1.]], transmission_plane_z_m=.04)
        data = solve(case)["refraction"]["displaced"][0]
        visit = data["reentries"][0]
        self.assertGreater(visit["direction"][0], 0.)
        self.assertLess(visit["direction"][2], 0.)
        self.assertAlmostEqual(visit["hits"][0]["point_m"][0]-data["hits"][1]["point_m"][0], .007)
        case["refraction"]["transmission_plane_z_m"] = .1
        visit = solve(case)["refraction"]["displaced"][0]["reentries"][0]
        self.assertEqual(visit["status"], "miss")
        self.assertEqual(visit["upstream"], [])
        case["refraction"].pop("transmission_plane_z_m")
        with self.assertRaisesRegex(ValueError, "external_mirror"):
            solve(case)

    def test_thermal_gradient(self):
        case = examples.load("lens_gradient")
        case["refraction"].update(reflections=True, return_plane_z_m=-.01,
                                  transmission_plane_z_m=.01, external_mirror=True)
        visit = solve(case)["refraction"]["displaced"][0]["reentries"][0]
        self.assertGreater(len(visit["path"]["segments"]), 1)
        self.assertEqual(visit["upstream"][0]["status"], "transmitted")
        self.assertGreater(visit["upstream"][0]["optical_path_m"], visit["optical_path_m"])
