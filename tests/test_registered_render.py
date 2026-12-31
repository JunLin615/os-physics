import unittest
import numpy as np

from os_physics import examples, export


class Registered(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.job = examples.load("analysis/instrument_heat")["instrument"]
        cls.obs = examples.solve("analysis/instrument_heat")["observations"]["optic"]

    def test_identity(self):
        def packet(**kw):
            return export.render_registered(self.job["packet"],self.job["pick"],self.obs,
                                            1,source="synthetic",**kw)
        base = packet(magnification=0)
        grown = packet(magnification=100,expected=base["identity"])
        def sample(p,**changes):
            obj = p["scene"]["objects"][0]
            hit = {k:obj[k] for k in ("id","instance","instance_path","design_id")}
            hit.update(face=obj["triangle_faces"][0],triangle=0,weights=[1,0,0],
                       mesh_point_mm=obj["vertices"][obj["triangles"][0][0]])
            hit.update(changes)
            return export.render_hit(p,hit)
        self.assertEqual(sample(base),sample(grown))
        row = sample(base)
        pose = self.obs["history"][1]
        moved = (np.add(row["reference_m"],row["residual_m"]) @
                 np.array(pose["rotation"]).T+pose["translation_m"])
        np.testing.assert_allclose(moved,row["deformed_m"],atol=1e-16)
        with self.assertRaisesRegex(ValueError,"registered CAD"):
            sample(base,instance="other")
        with self.assertRaisesRegex(ValueError,"re-register"):
            packet(expected=dict(base["identity"],pose_id="other"))
        with self.assertRaisesRegex(ValueError,"changed Mech"):
            export.render_registered(dict(self.job["packet"],pose_id="other"),self.job["pick"],
                                     self.obs,1,source="synthetic")
        with self.assertRaisesRegex(ValueError,"pick point"):
            export.render_registered(self.job["packet"],dict(self.job["pick"],weights=[1,0,0]),
                                     self.obs,1,source="synthetic")
