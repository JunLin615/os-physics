import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from os_physics import examples, layer_contact, field_store


class WallCoolant(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("analysis/layer_contact")
        self.stream = dict(capacity_rate_W_K=[.2, 0., 0., .1], inlet_K=[295., 330., 290., 298.],
                           segments=[dict(face=[name, 0, "all"], h_W_m2K=[1000., 250., 250., 800.],
                                          capacity_J_K=.4, initial_K=295.)
                                     for name in ("cap", "pad", "base")])
        self.job["thermal"]["coolant_streams"] = [self.stream]

    def test_stopped(self):
        self.job["thermal"]["times_s"] = [0., .5, 1., 3., 4.]
        rows = layer_contact.solve(**self.job)["result"]["history"]
        previous = [295.]*3
        for i, (row, dt) in enumerate(zip(rows, [.5, .5, 2., 1.])):
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            report, = row["coolant_streams"]
            rate = self.stream["capacity_rate_W_K"][i]
            self.assertAlmostEqual(report["heat_out_W"], rate*(report["outlet_K"]-report["inlet_K"]))
            self.assertAlmostEqual(row["rejected_J"], dt*(sum(row["sink_W"])+report["heat_out_W"]))
            for j, seg in enumerate(report["segments"]):
                ua = self.stream["segments"][j]["h_W_m2K"][i]*seg["area_m2"]
                wall = ua*(seg["wall_K"]-seg["outlet_K"])
                self.assertAlmostEqual(seg["storage_W"], .4*(seg["outlet_K"]-previous[j])/dt)
                self.assertAlmostEqual(wall, seg["storage_W"]+seg["heat_out_W"])
                previous[j] = seg["outlet_K"]
            if not rate:
                self.assertEqual(report["heat_out_W"], 0.)
                self.assertGreater(report["storage_W"], 0.)

    def test_constant_wall(self):
        self.stream.update(capacity_rate_W_K=[0., 0., .32, .32], inlet_K=310.,
                           segments=[dict(face=["base", 0, "all"], h_W_m2K=1000.,
                                          capacity_J_K=.32, initial_K=288.)])
        self.job["fixtures"].append(dict(face=["base", 0, "all"], fixed_K=300.))
        # C/dt = UA, so each stopped step halves the difference to 300 K.
        # At restart the outlet averages the old state, inlet and wall.
        rows = layer_contact.solve(**self.job)["summary"]
        for row, value in zip(rows, [294., 297., 907/3, (907/3+610)/3]):
            self.assertAlmostEqual(row["coolant_streams"][0]["outlet_K"], value)

    def test_travel(self):
        self.job.pop("friction_heat_to_faces")
        for law in self.job["interfaces"]:
            law["mu"] = 0.
        self.job["travel_m"] = [{"cap": [x, 0.]} for x in (0., .005, .01, 0.)]
        rows = layer_contact.solve(**self.job)["stages"]
        for a, b in zip(rows, rows[1:]):
            old = a["summary"][0]["coolant_streams"][0]["segments"]
            new = b["case"]["thermal"]["coolant_streams"][0]["segments"]
            self.assertEqual([seg["initial_K"] for seg in new], [seg["outlet_K"] for seg in old])
            self.assertAlmostEqual(b["result"]["history"][0]["imbalance_J"], 0.)

    def test_audit_restart(self):
        case = layer_contact.build(**self.job)
        opts = dict(source="synthetic", revision="test")
        with TemporaryDirectory() as root:
            path = Path(root)/"flow"
            field_store.stream(path, case, stop=2, **opts)
            field_store.stream(path, case, resume=True, **opts)
            field_store.stream(path, case, replay_from=0, **opts)
            for start in (0, 1, 2):
                audit = field_store.audit(path, start=start)
                self.assertAlmostEqual(audit["imbalance_J"], 0.)
                self.assertAlmostEqual(audit["summed_storage_J"], audit["enthalpy_change_J"])
                self.assertGreater(audit["coolant_out_J"][0], 0.)

    def test_invalid(self):
        for patch in [dict(capacity_rate_W_K=[.2, 0.]), dict(inlet_K=-1.), dict(capacity_rate_W_K=-.2)]:
            self.job["thermal"]["coolant_streams"] = [dict(self.stream, **patch)]
            with self.assertRaisesRegex(ValueError, "coolant"):
                layer_contact.solve(**self.job)
        self.job["thermal"]["coolant_streams"] = [self.stream]
        seg = self.stream["segments"][0]
        seg.pop("initial_K")
        with self.assertRaisesRegex(ValueError, "initial_K"):
            layer_contact.solve(**self.job)
        seg.pop("capacity_J_K")
        with self.assertRaisesRegex(ValueError, "stopped"):
            layer_contact.solve(**self.job)

    def test_named_pulse(self):
        from os_physics import import_contact
        job = examples.load("analysis/mount_supports")
        job["thermal"]["coolant_streams"] = [dict(
            capacity_rate_W_K=[.1, 0., .1], inlet_K=295.,
            segments=[dict(face=["hot", "mount"], h_W_m2K=1000., capacity_J_K=.4, initial_K=295.)])]
        run = import_contact.solve(**job)
        old = run["result"]["history"][1]["coolant_streams"][0]["outlet_K"]
        rows = run["vibration"]["transient"]
        for a, b in zip(rows, rows[1:]):
            report, = b["heat"]["coolant_streams"]
            self.assertEqual(report["capacity_rate_W_K"], 0.)
            self.assertAlmostEqual(report["storage_W"]*(b["time_s"]-a["time_s"]),
                                   .4*(report["outlet_K"]-old), places=12)
            old = report["outlet_K"]
