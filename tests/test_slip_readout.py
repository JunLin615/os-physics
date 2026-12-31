from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from os_physics import examples, project, segment_store


class Transfer(unittest.TestCase):
    def test_rotated_release(self):
        job = examples.load("workflow/slip_readout")["inputs"]["assembly"]
        job["release"]["segments"] = [dict(dt_s=1e-6)]
        plain = project.run(job,"follower_solid")["pulse"]
        spin = Rotation.from_rotvec([.2,.1,-.3]).as_matrix()
        for s in job["steps"]:
            s["loads"]["shoe"]["translation_m"] = (spin @ s["loads"]["shoe"]["translation_m"]).tolist()
            for name in job["bodies"]:
                s["loads"].setdefault(name,{})["rotation"] = spin.tolist()
        result = project.run(job,"follower_solid")
        pulse = result["pulse"]
        current = result["history"][-1]["bodies"]["shoe"]["current_m"]
        np.testing.assert_allclose(np.array(pulse["structure"]["nodes_m"])+pulse["initial"]["relative_m"],
                                   current,rtol=0,atol=1e-17)
        a,b = [project.run(p,"solid_pulse")["steps"][0] for p in (plain,pulse)]
        np.testing.assert_allclose(np.array(a["relative_m"])@spin.T,b["relative_m"],atol=1e-13)
        self.assertAlmostEqual(a["before_J"],b["before_J"],places=12)
        job["bodies"]["shoe"]["fixed_axes"]["x+"] = [0]
        with self.assertRaisesRegex(ValueError,"oblique"):
            project.run(job,"follower_solid")

    def test_archived_slip(self):
        steps = examples.solve("workflow/slip_readout")["steps"]
        seat = steps["seat"]["fields"]["history"][-1]
        pulse = steps["release"]["case"]
        self.assertEqual(pulse["thermal"]["initial_K"],seat["bodies"]["shoe"]["temperature_K"])
        detector = steps["detector"]["fields"]
        with TemporaryDirectory() as root:
            path = root+"/slip"
            segment_store.create(path,pulse,analysis="solid_pulse",source="test",revision="a")
            a = segment_store.advance(path,revision="a",budget=7)
            b = segment_store.advance(path,revision="a",checkpoint=a["checkpoint"])
            self.assertTrue(b["complete"])
            camera = examples.load("workflow/slip_readout")["steps"][-1]["case"]
            archived = segment_store.expose(path,camera,near="near",far="far")
            for i,row in enumerate(archived["exposures"]):
                self.assertAlmostEqual(row["near"]["captured_J"],8e-8/(1+i),places=18)
                for field in ("reading_rad","shape_contribution_rad","rigid_reading_rad"):
                    np.testing.assert_allclose(row[field],detector["exposures"][i][field],atol=2e-15,rtol=0)

    def test_replay(self):
        for name,path,unit in [("etalon","absorbed_W","W"),
                ("chamber_loop","steps/1/cooling/sealed/tanks/cold/gas_Pa","Pa"),
                ("follower_slip","restart/cumulative_slip_J","J")]:
            key = "analysis/"+name
            saved = project.record(examples.load(key),analysis=examples.catalog()[key]["analysis"],
                                   revision="test",source="synthetic",readings={path:dict(unit=unit,absolute=0)})
            self.assertTrue(project.replay(saved)["within"])
