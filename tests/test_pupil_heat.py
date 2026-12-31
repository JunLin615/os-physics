import unittest
import importlib.util
import numpy as np
from os_physics import pupil_heat, quadratic_heat


@unittest.skipUnless(importlib.util.find_spec("shapely"),"optional footprint geometry")
class Heat(unittest.TestCase):
    def test_edge_and_shadow(self):
        points = np.array([[0,0,0],[1,0,0],[1,1,1],[0,1,0]])
        faces = [[0,1,2],[0,2,3]]
        args = (points,faces,[.5,.5,0],[[1,0,0],[0,1,0]],[1,1],np.array([[6.]]),3)
        loads,power,coverage = pupil_heat.deposit(*args)
        np.testing.assert_allclose(power,[3,3])
        np.testing.assert_allclose(coverage,1)
        for load in loads:
            rows = np.array(load["samples_W"])
            np.testing.assert_allclose(rows[:,:3].T@rows[:,3],1)
        # Same projection, opaque screen behind the inclined part where z > 1/2.
        loads,power,coverage = pupil_heat.deposit(*args,blockers=[[[0,0,.5],[2,0,.5],[0,2,.5]]])
        np.testing.assert_allclose(power,[.75,.75])
        np.testing.assert_allclose(coverage,.25)

    def test_consistent(self):
        mesh = dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],tetrahedra=[[0,1,2,3]],material_ids=[0])
        faces = [[0,2,1]]
        thermal = dict(conductivity_W_mK=[1.],reference_K=300.,
                       baths=[dict(faces=faces,h_W_m2K=3.,bath_K=300.)])
        grid,fields,parents,skin = pupil_heat.refine(mesh,thermal,faces,{0},2)
        self.assertEqual(len(parents),4)
        f = [r for _,r in skin]
        loads,power,coverage = pupil_heat.deposit(grid["nodes_m"],f,[.5,.5,0],
            [[1,0,0],[0,-1,0]],[1,1],np.array([[6.]]),1)
        result = quadratic_heat.solve(**grid,**dict(fields,fluxes=loads))
        np.testing.assert_allclose(coverage,.5)
        self.assertAlmostEqual(result["input_W"],3.)
        np.testing.assert_allclose(result["temperature_K"]+result["mid_temperature_K"],302,atol=1e-11,rtol=0)

    def test_cell_mode(self):
        # Intensity projected onto the constant cell mode equals coverage squared.
        from unittest.mock import patch
        xyz = [[0,0,0],[1,0,0],[0,1,0]]
        record = dict(fields={"a":dict(points_m=xyz)},identity={},source="synthetic",
                      time_s=0,frame="bench",scene=dict(objects=[dict(triangles=[[0,1,2]])]))
        plane = dict(wavelength_nm=500,ex=[[[1.,0],[1.,0]]],ey=[[[0,0],[0,0]]])
        probes = [(0,0,0,[1,0,0,.25]),(0,0,0,[0,1,0,.25])]
        hits = [dict(id="a",triangle=0)]*2
        for h,expected in [(0,.25),(125e-9,0)]:
            samples = [dict(reference_m=x,residual_m=[0,0,z],temperature_K=300.)
                       for x,z in zip(xyz,[0,h])]
            with patch("os_physics.export.render_hit",side_effect=samples):
                r = pupil_heat.coherent(record,plane,probes,hits,[[1,0,0],[0,1,0]],(1,2))
            np.testing.assert_allclose(r["mode_fraction"],[[expected,0]],atol=1e-30)
            self.assertIsNone(r["phase_rad"][0][1])
