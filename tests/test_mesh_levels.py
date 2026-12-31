from collections import Counter
import unittest
import numpy as np
from os_physics import bench, gmsh


class MeshLevels(unittest.TestCase):
    def test_conformity(self):
        spec = bench.example()["assembly"]["bodies"]["hot"]["mesh"]
        old = gmsh.read(frame="lab",**spec)
        for _ in range(2):
            result = gmsh.refine(frame="lab",**spec)
            spec = dict(spec,text=result["text"])
            new = gmsh.read(frame="lab",**spec)
            self.assertEqual(new["unlabelled_faces"],4*old["unlabelled_faces"])
            parents = [result["parents"][str(tag)] for tag in new["cell_tags"]]
            self.assertEqual(Counter(parents),Counter({k:8 for k in old["cell_tags"]}))
            def volumes(mesh):
                p = np.array(mesh["nodes_m"])[mesh["tetrahedra"]]
                return np.linalg.det(p[:,1:]-p[:,:1])/6
            np.testing.assert_allclose(volumes(new),np.repeat(volumes(old)/8,8),rtol=1e-12)
            for label,patch in result["before"].items():
                for key,value in patch.items():
                    np.testing.assert_allclose(value,result["after"][label][key],atol=1e-17)
            old = new
