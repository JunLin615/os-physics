import json
import unittest
import numpy as np

from os_physics import solid_loop


def bend():
    job = solid_loop.example()
    polygon = [(1,1),(3.5,1),(3.5,2),(2,2),(2,3.5),(1,3.5)]
    vertices = [[x*.01,y*.01,z] for z in (.01,.02) for x,y in polygon]
    top = [(0,1,3),(1,2,3),(0,3,5),(3,4,5)]
    triangles = [t[::-1] for t in top]+[tuple(i+6 for i in t) for t in top]
    for i in range(6):
        j = (i+1)%6
        triangles.extend([(i,j,j+6),(i,j+6,i+6)])
    job.update(interfaces=[],heaters=[],audit_m=1e-14,subtract_jackets="shell",
               jackets=[dict(body="base",node=0,h_W_m2K=100,
                             vertices_m=[vertices[i] for i in t]) for t in triangles])
    del job["bodies"]["plate"]
    job["bodies"]["base"] = dict(initial_K=[300]*75,grid=dict(shape=[5,5,3],spacing_m=[.01]*3,
        capacity_J_m3K=1e6,generation_W_m3=1e6,k_W_mK=10))
    return job


class ShellChannel(unittest.TestCase):
    def test_bend(self):
        job = bend()
        result = solid_loop.solve(**job)
        json.dumps(result,allow_nan=False)
        cut = result["jacket_audit"]["base"]
        self.assertEqual(cut["empty_cells"],[31,32,36])
        self.assertAlmostEqual(cut["removed_m3"],4e-6,15)
        self.assertAlmostEqual(sum(result["patch_area_m2"]),.0018,15)
        self.assertEqual(result["auxiliary_offset"],72)
        self.assertAlmostEqual(result["totals"]["input_J"],142)
        body = result["bodies"]["base"]
        self.assertIsNone(body["temperature_K"][31])
        # Independent area accounting on the two half-cut cells.
        self.assertEqual(len([r for r in cut["conducting_faces"]
                              if abs(r["fraction"]-.5)<1e-12]),8)
        for step,old,new in zip(result["steps"],result["history_K"],result["history_K"][1:]):
            dt = step["thermal"]["times_s"][-1]
            t = np.array(new)
            power = (t[np.array(result["patch_nodes"])[:,0]]-t[-1])*100*result["patch_area_m2"]
            np.testing.assert_allclose(step["thermal"]["patch_W"],power)
            cap = np.array(cut["solid_fraction"])
            self.assertAlmostEqual((t[:-1]-old[:-1]) @ cap[cap>0],dt*(71-sum(power)))

    def test_open(self):
        job = bend()
        job["jackets"].pop()
        with self.assertRaisesRegex(ValueError,"closed"):
            solid_loop.solve(**job)

    def test_skew_and_table(self):
        job = bend()
        # Unit-determinant shear of the prism, exact cap and side areas.
        for face in job["jackets"]:
            face["vertices_m"] = [[x+.2*z,y+.3*z,z+.001] for x,y,z in face["vertices_m"]]
        result = solid_loop.solve(**job)
        self.assertAlmostEqual(result["jacket_audit"]["base"]["removed_m3"],4e-6,15)
        self.assertAlmostEqual(sum(result["patch_area_m2"]),
                               1e-4*(8+5*np.sqrt(1.04)+5*np.sqrt(1.09)),15)
        job = bend()
        baseline = solid_loop.solve(**job)
        grid = job["bodies"]["base"]["grid"]
        del grid["k_W_mK"],grid["capacity_J_m3K"]
        grid["materials"] = dict(all=dict(nodes=list(range(75)),density_kg_m3=2000,
            k_W_mK=dict(source="synthetic",csv_text="T_K,k_W_mK\n290,10\n310,10"),
            cp_J_kgK=dict(source="synthetic",csv_text="T_K,cp_J_kgK\n290,500\n310,500")))
        np.testing.assert_allclose(solid_loop.solve(**job)["history_K"],baseline["history_K"],
                                   rtol=0,atol=1.e-9)

    def test_fold(self):
        job = bend()
        for face in job["jackets"]:
            face["vertices_m"] = [[x,y,.005] if [x,y,z]==[.01,.01,.02] else [x,y,z]
                                  for x,y,z in face["vertices_m"]]
        with self.assertRaisesRegex(ValueError,"self-intersection"):
            solid_loop.solve(**job)
