import unittest

import numpy as np

from os_physics import examples, project


class Readout(unittest.TestCase):
    def test_fixed_beam_and_restart(self):
        r = examples.solve("workflow/hot_readout")["steps"]
        pulse = r["pulse"]["fields"]
        self.assertIsNone(pulse["invalid_since_s"])
        face = pulse["inertial_observations"]["optic"]
        preload = r["mount"]["fields"]["observations"]["optic"]["history"][1]
        self.assertEqual(face["history"][0]["displacement_m"],preload["displacement_m"])
        row = pulse["steps"][-1]
        u = np.array(preload["displacement_m"])+np.array(row["inertial_m"])[face["nodes"]]
        np.testing.assert_array_equal(face["history"][-1]["displacement_m"],u)
        gate = r["detector"]["fields"]["exposures"][0]
        self.assertTrue(gate["detected"])
        self.assertAlmostEqual(gate["near"]["captured_J"],6e-8,places=16)
        self.assertAlmostEqual(gate["far"]["missed_J"],2e-8,places=16)
        case = r["pulse"]["case"]
        steps = case.pop("segments")
        a = project.run(dict(case,segments=steps[:5]),"solid_pulse")
        b = project.run(dict(case,segments=steps[5:],restart=a["restart"]),"solid_pulse")
        self.assertEqual(b["steps"],pulse["steps"][5:])
        self.assertEqual(b["inertial_observations"]["optic"]["history"][0]["displacement_m"],
                         face["history"][5]["displacement_m"])

    def test_branch_failure_persists(self):
        job = examples.load("workflow/hot_readout")["inputs"]["mount"]
        case = project.run(job,"import_contact")["pulse"]
        case["segments"] = case["segments"][:1]
        large = dict(relative_m=[[.0001,0,0]]*8+[[0,0,0]]*8)
        a = project.run(dict(case,initial=large),"solid_pulse")
        b = project.run(dict(case,restart=a["restart"]),"solid_pulse")
        for row in [a,b]:
            self.assertEqual(row["invalid_since_s"],0.)
            self.assertNotIn("inertial_observations",row)

    def test_ports_replay(self):
        job = examples.load("analysis/return_ports")
        r = project.record(job,analysis="return_ports",revision="synthetic",source="test",
                           readings={"combined/collected_W/0":dict(unit="W",absolute=0)})
        self.assertTrue(project.replay(r)["within"])

    def test_archived_gates(self):
        from tempfile import TemporaryDirectory
        from os_physics import segment_store as store
        job = examples.load("workflow/hot_readout")
        detector = job["steps"][-1]["case"]
        detector["criteria"] = dict(target_rad=[1e-6,-2e-6],limit_rad=1e-6)
        detector["exposures"].append(dict(near_s=[1e-7,5.2e-6],far_s=[3.9e-6,14.5e-6]))
        result = project.run(job,"workflow")["steps"]
        with TemporaryDirectory() as root:
            path = root+"/db"
            store.create(path,result["pulse"]["case"],analysis="solid_pulse",source="test",revision="r")
            store.advance(path,revision="r",budget=3)
            with self.assertRaisesRegex(ValueError,"beyond"):
                store.expose(path,detector,near="optic",far="reference")
            store.advance(path,revision="r")
            archived = store.expose(path,detector,near="optic",far="reference")
            self.assertFalse(archived["exposure_summary"]["within"])
            for row,expected in zip(archived["exposures"],result["detector"]["fields"]["exposures"],strict=True):
                for field in ("reading_rad","shape_contribution_rad","rigid_reading_rad"):
                    np.testing.assert_allclose(row[field],expected[field],atol=2e-15,rtol=0)
                for side in ("near","far"):
                    for field in ("captured_J","missed_J","charge_C"):
                        self.assertAlmostEqual(row[side][field],expected[side][field],places=18)
