import unittest
import numpy as np
from os_physics import examples, return_wave


class Return(unittest.TestCase):
    def test_piston_and_edge(self):
        forward = examples.solve("analysis/aperture_waves")["forward"]
        forward["plane"]["ey"] = forward["plane"]["ex"]
        z = forward["output_z_nm"]*1e-9
        opt = dict(nodes_m=[[0,0,z],[125e-9,0,z],[0,125e-9,z]],
                   displacement_m=[[0,0,62.5e-9]]*3,triangles=[[0,1,2]],
                   frame="cell",translation_m=[0,0,0],reflection=[-1,0],source="synthetic")
        result = return_wave.solve(forward,**opt)
        self.assertEqual(result["unmapped_yx"],[[1,1]])
        request = result["request"]
        self.assertEqual(request["origin_nm"],[0,-125])
        self.assertEqual(request["plane"]["ex"][0][1],[0,0])
        x,y = (np.array(request["plane"][key])[1,0] for key in ("ex","ey"))
        real,imag = forward["plane"]["ex"][0][0]
        np.testing.assert_allclose(x,[imag,-real],atol=1e-14)
        np.testing.assert_allclose(y,-x)
        with self.assertRaises(ValueError):
            return_wave.solve(forward,**dict(opt,reflection=[2,0]))
