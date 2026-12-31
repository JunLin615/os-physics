import unittest

import numpy as np

from os_physics import follower_wear,gmsh
from test_follower_wear import job


class Clip(unittest.TestCase):
    def test_crease(self):
        spec = job()["geometry"]["bodies"]["shoe"]["mesh"]
        old = gmsh.read(**spec)
        x = np.array(old["nodes_m"])
        x[1,2] += .001
        x[[5,7],0] -= .002
        follower_wear._replace_nodes(spec,x)
        wear = [1e-9,2e-9,1e-9,3e-9]+[0]*4
        with self.assertRaisesRegex(ValueError,"wall junction"):
            follower_wear._cut(spec,["z-"],{},"walls",wear)
        cut = follower_wear._cut(spec,["z-"],{},"clip",wear)
        new = gmsh.read(**spec)
        y = np.asarray(new["nodes_m"])
        def volume(nodes,cells):
            t = nodes[cells]
            return np.linalg.det(t[:,1:]-t[:,:1]).sum()/6
        self.assertAlmostEqual(volume(x,old["tetrahedra"])-volume(y,new["tetrahedra"]),7e-9,19)
        self.assertEqual(new["unlabelled_faces"],0)
        self.assertEqual(new["faces"].keys(),old["faces"].keys())
        self.assertEqual(new["node_tags"][:4],old["node_tags"][4:])
        for k,rows in new["faces"].items():
            if k=="z-":
                continue
            for tri in rows:
                def on(face):
                    a,b,c = x[face]
                    normal = np.cross(b-a,c-a)
                    return max(abs((y[tri]-a) @ normal))/np.linalg.norm(normal)<1e-14
                self.assertTrue(any(on(f) for f in old["faces"][k]))
        self.assertEqual(len(cut["parent_cells"]),len(new["tetrahedra"]))

    def test_research(self):
        j = job()
        j.update(directions=dict(shoe="clip"),retain_uncut=True)
        result = follower_wear.solve(**j)
        first,second = result["history"]
        self.assertAlmostEqual(first["cuts"]["shoe"]["removed_m3"],24e-12,17)
        self.assertAlmostEqual(first["ledger"]["chip_error_J"],0.,11)
        self.assertEqual(second["ledger"]["cumulative_slip_J"],first["ledger"]["cumulative_slip_J"])
        mesh = gmsh.read(**result["job"]["geometry"]["bodies"]["shoe"]["mesh"])
        self.assertGreater(len(mesh["faces"]["z-"]),2)
        np.testing.assert_allclose(np.asarray(mesh["nodes_m"])[mesh["node_sets"]["z-"],2],
                                   .01+240e-9,rtol=0.,atol=1e-15)
