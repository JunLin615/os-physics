import unittest

import numpy as np

from benchmarks.shoe_strip_graded import _sample_history, compare
from benchmarks.shoe_strip_pulse import pulse
from os_physics import mesh


class MaterialQuadrature(unittest.TestCase):
    def test_uniform_source(self):
        charts = []
        for n in (1, 3):
            f = [0., .1, .5, 1.] if n == 3 else [0., 1.]
            g = mesh.solve([1, n, n], [.02, .01, .01], "shoe", axis_fractions={"y": f, "z": f})
            ids = g["node_sets"]["x+"]
            charts.append(dict(yz_m=np.array(g["nodes_m"])[ids, 1:],
                               local_faces=np.searchsorted(ids, g["faces"]["x+"])))
        rows = [dict(ramp=True, restarted=False, mu=.2, signed_Pa=[1e6]*4,
                     trial_Pa=[[t, 0.]]*4) for t in (0., 1e6)]
        for chart in charts:
            energy = pulse(_sample_history(rows, chart, 1), 2, 0)[0]
            # 0.2 MPa cap reached after 0.2 µm travel, then 0.3 and 0.5 µm slip.
            np.testing.assert_allclose(energy.sum(axis=1), [6e-6, 1e-5], rtol=1e-12, atol=0.)

    def test_same_faces(self):
        a = compare(True, bins=2, depths=(2,))
        b = compare(True, bins=2, depths=(2,), thermal_quadrature=True)
        np.testing.assert_allclose(a["stage_J"], b["stage_J"], atol=0., rtol=1e-12)
        self.assertAlmostEqual(a["cases"][0]["exposure_K"], b["cases"][0]["exposure_K"],
                               delta=1e-17)
