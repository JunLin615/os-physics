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

    def test_reversal(self):
        self.stream.update(reverse=[False, True, False, True], capacity_rate_W_K=[.2, .1, 0., .3])
        rows = layer_contact.solve(**self.job)["result"]["history"]
        previous = [295.]*3
        for i, row in enumerate(rows):
            report, = row["coolant_streams"]
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            rate = self.stream["capacity_rate_W_K"][i]
            upstream = self.stream["inlet_K"][i]
            for j in ([2, 1, 0] if i % 2 else [0, 1, 2]):
                cell = report["segments"][j]
                self.assertAlmostEqual(cell["inlet_K"], upstream)
                ua = self.stream["segments"][j]["h_W_m2K"][i]*cell["area_m2"]
                upstream = (ua*cell["wall_K"]+rate*upstream+.4*previous[j])/(ua+rate+.4)
                self.assertAlmostEqual(cell["outlet_K"], upstream)
                previous[j] = upstream
            self.assertAlmostEqual(report["outlet_K"], upstream)
            self.assertAlmostEqual(report["heat_out_W"], rate*(upstream-report["inlet_K"]))

    def test_reverse_constant(self):
        self.job["thermal"]["coolant_streams"] = [dict(
            reverse=True, capacity_rate_W_K=.2, inlet_K=295.,
            segments=[dict(face=[name, 0, "all"], h_W_m2K=800.)
                      for name in ("cap", "pad", "base")])]
        stream, = self.job["thermal"]["coolant_streams"]
        a = layer_contact.solve(**self.job)["summary"]
        stream["segments"].reverse()
        stream.pop("reverse")
        b = layer_contact.solve(**self.job)["summary"]
        for x, y in zip(a, b):
            self.assertEqual(x["coolant_streams"][0]["segments"], y["coolant_streams"][0]["segments"][::-1])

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
        self.stream["reverse"] = [True, False, False, True]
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

    def test_reverse_restart(self):
        self.stream.update(reverse=[False, True, False, True], capacity_rate_W_K=[.2, .1, 0., .3])
        case = layer_contact.build(**self.job)
        with TemporaryDirectory() as root:
            path = Path(root)/"flow"
            opts = dict(source="synthetic", revision="test")
            field_store.stream(path, case, stop=2, **opts)
            field_store.stream(path, case, resume=True, **opts)
            self.assertAlmostEqual(field_store.audit(path)["imbalance_J"], 0.)
            self.assertAlmostEqual(field_store.audit(path, start=2)["coolant_out_J"][0], .1621678876)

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
        for patch in [dict(capacity_rate_W_K=[.2, 0.]), dict(inlet_K=-1.), dict(capacity_rate_W_K=-.2),
                      dict(reverse=1), dict(reverse=[True])]:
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

    def test_axial_reversal(self):
        self.stream.update(axial_W_K=[.2, .5], reverse=[True, False, True, False])
        self.stream["segments"][0]["initial_K"] = 320.
        rows = layer_contact.solve(**self.job)["summary"]
        for row in rows:
            a, b, c = row["coolant_streams"][0]["segments"]
            self.assertAlmostEqual(a["axial_out_W"], .2*(a["outlet_K"]-b["outlet_K"]))
            self.assertAlmostEqual(c["axial_out_W"], .5*(c["outlet_K"]-b["outlet_K"]))
            for cell in (a, b, c):
                self.assertAlmostEqual(cell["wall_out_W"], cell["heat_out_W"]+cell["storage_W"]
                                       +cell["axial_out_W"])
        self.stream["axial_W_K"] = [.2]
        with self.assertRaisesRegex(ValueError, "axial_W_K"):
            layer_contact.solve(**self.job)

    def test_stopped_heater_restart(self):
        self.stream.update(capacity_rate_W_K=0., inlet_K=310.,
                           segments=[dict(face=["base", 0, "all"], h_W_m2K=1000.,
                                          capacity_J_K=.32, initial_K=300.,
                                          source_W=[.64, 0., 1.28, 0.])])
        self.job["fixtures"].append(dict(face=["base", 0, "all"], fixed_K=300.))
        rows = layer_contact.solve(**self.job)["result"]["history"]
        for row, value in zip(rows, [301., 300.5, 302.25, 301.125]):
            self.assertAlmostEqual(row["coolant_streams"][0]["outlet_K"], value)
            self.assertAlmostEqual(row["imbalance_J"], 0.)
        case = layer_contact.build(**self.job)
        with TemporaryDirectory() as root:
            path = Path(root)/"heated"
            opts = dict(source="synthetic", revision="test")
            field_store.stream(path, case, stop=2, **opts)
            field_store.stream(path, case, resume=True, **opts)
            for start, joules in [(0, 1.92), (2, 1.28)]:
                audit = field_store.audit(path, start=start)
                self.assertAlmostEqual(audit["imbalance_J"], 0.)
                self.assertAlmostEqual(audit["coolant_source_J"][0], joules)

    def test_source_remains_on_reversal(self):
        self.stream.update(reverse=[False, True, False, True], capacity_rate_W_K=.2)
        self.stream["segments"][0]["source_W"] = [.5, .25, .5, .25]
        for i, row in enumerate(layer_contact.solve(**self.job)["result"]["history"]):
            report, = row["coolant_streams"]
            watts = .25 if i % 2 else .5
            self.assertEqual(report["source_W"], watts)
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            for j, cell in enumerate(report["segments"]):
                self.assertAlmostEqual(cell["wall_out_W"]+(0. if j else watts),
                                       cell["storage_W"]+cell["heat_out_W"])
