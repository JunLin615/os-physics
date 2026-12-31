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
