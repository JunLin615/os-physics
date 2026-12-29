import unittest
import numpy as np

from benchmarks.feedback_gauge import inputs, compare


class SurfacePhase(unittest.TestCase):
    def test_triangle_second_moment(self):
        case, _, _ = inputs()
        xyz = np.asarray(case["structure"]["nodes_m"])
        edges = [[1,0],[2,0],[1,2]]
        def field(nodes):
            x = nodes[:,0]/.001
            return np.column_stack((1e-8*x,0*x,1e-8*x**2)).tolist()
        state = dict(frame="bench", displacement_m=field(xyz), mid_edges=edges,
                     mid_displacement_m=field(xyz[edges].mean(axis=1)))
        fields = dict(structure=state, temperature_K=[300.]*4)

        def optical(request):
            values = [dict(shift_rad=4*np.pi*1e-8*(p[0]/.001)**2/600e-9)
                      for p in request["points_m"]]
            return dict(result=dict(samples=values))
        result = compare(case, fields, optical)
        self.assertAlmostEqual(result["mean_strain"]*1e6,10)
        self.assertAlmostEqual(result["mean_z_m"]*1e9,10/6)
        self.assertAlmostEqual(result["centroid_bias_rad"], -4*np.pi/60/18)
        self.assertLess(abs(result["closure_rad"]),1e-12)
        with self.assertRaisesRegex(ValueError, "phase"):
            compare(case, fields, lambda _: dict(result=dict(samples=[])))
