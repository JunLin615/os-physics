import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from os_physics import cad, cad_shared, gmsh

try:
    import gmsh as kernel
except (ImportError,OSError):
    kernel = None


@unittest.skipUnless(kernel,"optional Gmsh STEP importer")
class Shared(unittest.TestCase):
    def geometry(self, overlap=False):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name)/"bearing.step"
        kernel.initialize([],readConfigFiles=False,interruptible=False)
        try:
            kernel.option.setNumber("General.Terminal",0)
            occ = kernel.model.occ
            core = occ.addCylinder(0,0,0,0,0,4,2)
            sleeve = occ.addCylinder(0,0,0,0,0,4,3)
            if not overlap:
                occ.cut([(3,sleeve)],[(3,core)],removeTool=False)
            occ.synchronize()
            kernel.write(str(path))
        finally:
            kernel.finalize()
        rows = sorted(cad.prepare(path)["solids"],key=lambda r:r["solid"]["volume_mm3"])
        return path,dict(core=rows[0]["solid"],sleeve=rows[1]["solid"])

    def test_cylinder(self):
        path,bodies = self.geometry()
        for axis,cut,areas in (("z",1,[4*np.pi,12*np.pi]),("x",0,[8*np.pi]*2)):
            result = cad_shared.prepare(path,frame="fixture",bodies=bodies,
                                        size_mm=1,axis=axis,cuts_mm=[cut])
            state = json.loads(json.dumps(result,allow_nan=False))
            parts = {k:gmsh.read(**v["mesh"]) for k,v in state["bodies"].items()}
            pairs = [(k,p) for k,p in state["patches"].items() if len(p["bodies"])==2]
            self.assertEqual(len(pairs),2)
            for (key,row),area in zip(pairs,areas):
                self.assertAlmostEqual(row["cad_m2"]*1e6,area)
                left,right = (parts[k] for k in row["bodies"])
                self.assertEqual(row["mesh_m2"],left["patches"][key]["area_m2"])
                self.assertAlmostEqual(row["mesh_m2"],right["patches"][key]["area_m2"])
                self.assertEqual(len(row["node_pairs"]),len(left["node_sets"][key]))
                for i,j in row["node_pairs"]:
                    self.assertEqual(left["nodes_m"][i],right["nodes_m"][j])
                a,b = (s["patches"][key]["outward_area_m2"] for s in (left,right))
                np.testing.assert_allclose(np.add(a,b),0.,atol=1e-17)

    def test_overlap(self):
        path,bodies = self.geometry(True)
        with self.assertRaisesRegex(ValueError,"overlapping"):
            cad_shared.prepare(path,frame="fixture",bodies=bodies,size_mm=1)

    def test_follower(self):
        from os_physics.follower_solid import solve

        path, names = self.geometry()
        geometry = cad_shared.prepare(path, frame="fixture", bodies=names,
                                      size_mm=1, cuts_mm=[1])
        bodies = {}
        for name, initial in (("core", 310.), ("sleeve", 300.)):
            skin = [k for k,p in geometry["patches"].items() if len(p["bodies"]) == 2]
            support, = [k for k,p in geometry["patches"].items()
                        if p["bodies"] == [name] and p["band"] == 0]
            bodies[name] = dict(skin=skin, fixed_axes={support:[0,1,2]},
                                material=dict(E_Pa=1e9, nu=.25, alpha_per_K=1e-5),
                                initial_K=initial, reference_K=300.,
                                capacity_J_m3K=1e6, conductivity_W_mK=20.)
        pair = dict(source="core", target="sleeve", kn_Pa_m=1e10,
                    search_m=1e-5, h_W_m2K=100., slope_W_KN=.001)
        step = dict(dt_s=.1, loads=dict(core=dict(translation_m=[1e-6,0,0])))
        row, = solve(geometry=geometry, bodies=bodies, pairs=[pair], steps=[step])["history"]
        contact = row["contact"]
        core = contact["bodies"]["core"]
        self.assertLess(core["force_N"][0], 0.)
        self.assertLess(core["heat_W"], 0.)
        self.assertGreater(contact["closed_m2"], 0.)
        self.assertLess(contact["closed_m2"], 16*np.pi*1e-6)
        self.assertAlmostEqual(sum(b["stored_J"] for b in row["bodies"].values()), 0.)
        np.testing.assert_allclose(contact["residual"]["moment_Nm"], 0., atol=1e-14)
