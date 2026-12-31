import unittest

import numpy as np

from os_physics import examples, hot_etalon, etalon


def example():
    return examples.load("analysis/hot_backing")


class Backing(unittest.TestCase):
    def test_bow(self):
        job = example()
        row = hot_etalon.solve(**job)["steps"][0]
        gradient = (row["trial_K"][1]-row["trial_K"][0])/2e-6
        expected = -1e-5*gradient*((np.array([.25,1.25])*1e-6)**2+(.5e-6)**2)
        np.testing.assert_allclose(row["rear_m"][0],expected,atol=1e-21)
        self.assertLess(abs(row["cavity"]["imbalance_W"]),1e-14)
        self.assertEqual(row["coverage"]["mapped"],2)
        self.assertAlmostEqual((row["temperature_K"][0]-300)*.001,row["absorbed_W"]*.01,places=14)
        job["spatial"]["backing"]["translation_m"][0] = -1e-6
        with self.assertRaisesRegex(ValueError,"unmapped"):
            hot_etalon.solve(**job)

    def test_plane(self):
        job = example()
        job["spatial"].pop("backing")
        cold = etalon.solve(**job["optics"])
        r = complex(*cold["reflection"])
        for z in (0.,125e-9):
            job["spatial"]["rear_m"] = [[z,z]]
            row = hot_etalon.solve(**job)["steps"][0]
            load = r*np.exp(4j*np.pi*z/500e-9)
            gain = .8/(1-.6*load)
            self.assertAlmostEqual(row["absorbed_W"],cold["absorbed_W"]*abs(gain)**2,places=14)
            self.assertAlmostEqual(row["cavity"]["reflected_W"],
                                   cold["incident_W"]*abs(.8*load*gain-.6)**2,places=14)
        job["spatial"]["cavity"]["max_rounds"] = 1
        with self.assertRaisesRegex(ValueError,"unresolved external"):
            hot_etalon.solve(**job)

    def test_journal(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from os_physics import history_compare, segment_store as store
        with TemporaryDirectory() as root:
            for name in ("hot_etalon","hot_backing"):
                path = Path(root)/name
                job = examples.load("analysis/"+name)
                job["steps"] = [dict(dt_s=.01),dict(dt_s=.005,power_factor=2),
                                dict(dt_s=.01,power_factor=0)]
                direct = hot_etalon.solve(**job)
                store.create(path,job,analysis="hot_etalon",source="synthetic",revision="demo")
                options = dict(revision="demo",fields=["steps/0/absorbed_J"])
                token = store.advance(path,budget=1,**options)["checkpoint"]
                summary = store.advance(path,checkpoint=token,**options)["summary"]
                self.assertAlmostEqual(summary["steps/0/absorbed_J"]["sum"],direct["absorbed_J"])
                for i,expected in enumerate(direct["steps"]):
                    result = store.sample(path,i)["result"]
                    step = result["steps"][0]
                    self.assertEqual(step.pop("absorbed_J"),result["absorbed_J"])
                    self.assertEqual(step,expected)
                self.assertEqual(result["final_unit_response"],direct["final_unit_response"])
                self.assertEqual(store.advance(path,replay=True,**options)["summary"],summary)
            a = dict(path=path,site="layers",unit="J",kind="interval",field="absorbed_J")
            report = history_compare.compare(a,a,gates=[[[0,.015],[.015,.025]]])
            self.assertAlmostEqual(report["left_integral"][0],direct["absorbed_J"])
            self.assertEqual(report["gates"][0]["right"]["value"],[0.])
