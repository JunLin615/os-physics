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

    def test_facets(self):
        from os_physics import instrument
        job = self.job
        obs = instrument.facets(job["packet"],job["pick"],"bench")
        obs["history"] = [dict(displacement_m=[[1e-7,0,0]]*4,
            rotation=np.eye(3).tolist(),translation_m=[0,0,0],time_s=1,rms_m=1e-7)]
        entry = dict(pick=job["pick"],observation=obs,index=0)

        def scene(*specs):
            return export.render_assembly(job["packet"],list(specs),source="synthetic")

        with self.assertRaisesRegex(ValueError,"duplicate"):
            scene(entry,entry)
        packet = scene(entry)
        obj = packet["scene"]["objects"][0]
        hit = {k:obj[k] for k in ("id","instance","instance_path","design_id")}
        hit.update(face=0,triangle=0,weights=[1,0,0],
                   mesh_point_mm=obj["vertices"][obj["triangles"][0][0]])
        spec = dict(origin_m=[0,0,.01],u=[0,0,1],v=[0,1,0],
                    plane=dict(dx_nm=50,dy_nm=50,wavelength_nm=400,ex=[[[1,0]]],ey=[[[0,1]]]))
        screen = export.residual_aperture(packet,[[hit]],**spec)
        np.testing.assert_allclose(screen["plane"]["ex"],[[[-1,0]]],atol=1e-14)
        spec["origin_m"] = [0,0,0]
        with self.assertRaisesRegex(ValueError,"material points"):
            export.residual_aperture(packet,[[hit]],**spec)
        obs["triangles"][0].reverse()
        with self.assertRaisesRegex(ValueError,"oriented"):
            scene(entry)

    def test_oblique_projection(self):
        from os_physics import instrument
        job = self.job
        obs = instrument.facets(job["packet"],job["pick"],"bench")
        obs["history"] = [dict(displacement_m=[[1e-7,0,0]]*4,
            rotation=np.eye(3).tolist(),translation_m=[0,0,0],time_s=1,rms_m=1e-7)]
        packet = export.render_registered(job["packet"],job["pick"],obs,0,source="synthetic")
        obj = packet["scene"]["objects"][0]
        hit = {k:obj[k] for k in ("id","instance","instance_path","design_id")}
        hit.update(face=0,triangle=0,weights=[1,0,0],
                   mesh_point_mm=obj["vertices"][obj["triangles"][0][0]])
        spec = dict(origin_m=[0,0,.01],u=[.8,0,.6],v=[0,1,0],projected=True,
                    plane=dict(dx_nm=50,dy_nm=50,wavelength_nm=400,ex=[[[1,0]]],ey=[[[0,1]]]))
        screen = export.residual_aperture(packet,[[hit]],**spec)
        np.testing.assert_allclose(screen["phase_rad"],[[.6*np.pi]])
        spec["v"] = [0,-1,0]
        with self.assertRaisesRegex(ValueError,"front-facing"):
            export.residual_aperture(packet,[[hit]],**spec)
