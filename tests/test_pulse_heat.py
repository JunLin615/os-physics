import json
import unittest

from os_physics import examples, solve, solid_pulse
from test_tracking_pulse import drive


class Heat(unittest.TestCase):
    def test_integral(self):
        # Unit tetrahedron, node x=1 is the sole free thermal vertex.
        # T=302 at that vertex sets cell mean to 300.5 and k to 2.1.
        for modes in (None, 1):
            job = examples.load("analysis/solid_pulse")
            job.pop("harmonic")
            job.pop("links")
            storage = 2 + 4/24
            drain = .1*2.1*2/6
            job.update(sparse_modes=modes, segments=[dict(dt_s=.1, power_W=[
                0, (storage+drain)/.1, 0, 0, 0, 0, 0, 0])])
            law = dict(reference_K=[300], range_K=[[295,305]])
            job["thermal"].update(fixed_K={str(i):300 for i in range(8) if i!=1},
                                  capacity_law=dict(law, slope_J_m3K2=[2]),
                                  conductivity_law=dict(law, slope_W_mK2=[.2]))
            row, = solid_pulse.solve(**job)["steps"]
            self.assertAlmostEqual(row["temperature_K"][1], 302, places=10)
            self.assertAlmostEqual(row["stored_J"], storage, places=10)
            self.assertAlmostEqual(row["thermostat_out_J"]["0"], drain, places=10)
            self.assertLess(abs(row["thermal_residual_J"]), 1e-11)
            job["thermal"]["capacity_law"]["range_K"] = [[295,301]]
            with self.assertRaisesRegex(ValueError, "capacity range"):
                solid_pulse.solve(**job)

    def test_mount(self):
        job = examples.load("mesh_contact")
        job.pop("detector")
        mount = job["mount"]
        mount["bodies"]["hot"]["fixed_K"] = dict(mount=310)
        law = dict(reference_K=300, range_K=[290,330])
        mount["thermal"].update(capacity_law=dict(pad=dict(law, slope_J_m3K2=1000)),
                                conductivity_law=dict(pad=dict(law, slope_W_mK2=.2)))
        result = solve(job)
        pulse = result["pulse"]
        steps = result["response"]["steps"]
        self.assertEqual(len(pulse["thermal"]["fixed_K"]), 4)
        for s in steps:
            self.assertLess(abs(s["thermal_residual_J"]), 1e-11)
            for i in s["thermostat_out_J"]:
                self.assertEqual(s["temperature_K"][int(i)], 310)
        drives = pulse.pop("segments")
        saved = solid_pulse.solve(**pulse, segments=drives[:2])["restart"]
        rest = solid_pulse.solve(**pulse, segments=drives[2:], restart=json.loads(json.dumps(saved)))
        self.assertEqual(rest["steps"], steps[2:])
        pulse["thermal"]["fixed_K"] = {}
        with self.assertRaisesRegex(ValueError, "restart"):
            solid_pulse.solve(**pulse, segments=drives[2:], restart=saved)

    def test_follower(self):
        job = drive(1, 900)
        job["follower"]["hold_fixed"] = True
        with self.assertRaisesRegex(ValueError, "hold_fixed"):
            solve(job)
        job["mount"]["steps"][0]["loads"]["shoe"]["fixed_K"] = {"z-":301}
        job["follower"]["capacity_law"] = {
            name:dict(slope_J_m3K2=1000, reference_K=300, range_K=[270,350])
            for name in job["mount"]["bodies"]}
        result = solve(job)
        for s in result["response"]["steps"]:
            self.assertEqual(len(s["thermostat_out_J"]), 4)
            self.assertLess(abs(s["thermal_residual_J"]), 1e-11)
