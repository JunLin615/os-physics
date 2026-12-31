import tempfile
import unittest
from pathlib import Path

import numpy as np

from os_physics import cad, solve

try:
    import gmsh
except (ImportError, OSError):
    gmsh = None


class Binding(unittest.TestCase):
    def test_ambiguous_or_reused(self):
        face = dict(type="Plane", center_mm=[0]*3, bounds_mm=[0]*6, area_mm2=2.)
        with self.assertRaisesRegex(ValueError, "review"):
            cad._match({1: face, 2: face}, {"clamp": [face]}, 0, 0)
        with self.assertRaisesRegex(ValueError, "review"):
            cad._match({1: face}, {"clamp": [face, face]}, 0, 0)


@unittest.skipUnless(gmsh, "optional Gmsh STEP importer")
class Step(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)/"test.step"
        gmsh.initialize([], readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 10, 5)
            gmsh.model.occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()
        faces = sorted(cad.prepare(self.path)["faces"].values(), key=lambda f: f["center_mm"][2])
        self.groups = dict(zip(("base", "wall", "end"), [[f] for f in faces]))

    def test_guard(self):
        self.groups["wall"][0]["area_mm2"] += 1
        with self.assertRaisesRegex(ValueError, "review wall"):
            cad.prepare(self.path, groups=self.groups, size_mm=3)
        self.assertFalse(gmsh.isInitialized())

    def test_conduction_and_force(self):
        out = cad.solve(self.path, geometry=dict(groups=self.groups, size_mm=2),
                        source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                        fixed_axes=dict(base=[0,1,2]), fixed_K=dict(base=300), reference_K=300,
                        conductivity_W_mK=100, datum="base", observe=["wall", "end"],
                        power_W=dict(end=1), pressure_Pa=dict(end=1e4))
        r = out["result"]
        audit = out["case"]["metadata"]["cad"]
        self.assertAlmostEqual(audit["volume_mm3"], 250*np.pi)
        area = audit["patches"]["end"]["area_m2"]
        self.assertAlmostEqual(sum(r["applied_power_W"]), 1.)
        self.assertAlmostEqual(r["balance_W"], 0.)
        self.assertAlmostEqual(np.sum(r["structure"]["reaction_N"], axis=0)[2], area*1e4)
        # Polygonal cylinder approximates the continuum axial thermal resistance.
        self.assertAlmostEqual(max(r["temperature_K"])-300, .01/(100*area), delta=.05)
        wall = out["surfaces"]["wall"]
        row = wall["history"][0]
        x = np.array(wall["points_m"])
        np.testing.assert_allclose((x+row["residual_m"]) @ np.transpose(row["rotation"])
                                   + row["translation_m"], x+row["displacement_m"], atol=1e-14)
        self.assertEqual(solve(out["case"]), r)

        packet = dict(schema="os-mech/observation/1", observation_id="known",
                      units="mm", coordinates="world", winding="ccw_outward",
                      instances=[dict(id=None, vertices_mm=(1000*x).tolist(),
                                      triangles=wall["triangles"],
                                      triangle_faces=[0]*len(wall["triangles"]))])
        options = dict(instance=None, face=0, observation_id="known",
                       tolerance_m=1e-10, max_angle_deg=5)
        mapped = cad.return_face(out, "wall", packet, **options)
        self.assertTrue(mapped["complete"])
        vertices = mapped["render"]["objects"][0]["vertices"]
        np.testing.assert_allclose(vertices, 1000*(x+row["displacement_m"]), atol=1e-10)
        packet["instances"][0]["triangles"] = [tri[::-1] for tri in wall["triangles"]]
        reversed_face = cad.return_face(out, "wall", packet, **options)
        self.assertFalse(reversed_face["complete"])
        self.assertIsNone(reversed_face["optics"])
        self.assertIsNone(reversed_face["render"])
        packet["observation_id"] = "other"
        with self.assertRaisesRegex(ValueError, "observation"):
            cad.return_face(out, "wall", packet, **options)
