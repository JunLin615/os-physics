import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class TractionJump(unittest.TestCase):
    def test_quadratic_thermal_trace(self):
        # Fully fixed. Only the upper solid expands. On z=0 the signed
        # traction jump is +100 x² Pa along z. Mean(x^k)=2/((k+1)(k+2)).
        c = dict(kind="solid",frame="bench",fixed=list(range(15)),traction_jump_count=1,
                 nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]],
                 tetrahedra=[[0,1,2,3],[2,0,1,4]],material_ids=[0,1],
                 delta_K=[0,10,0,5,4],materials=[
                     dict(E_Pa=1e6,nu=0,alpha_per_K=0,
                          alpha_law=dict(slope_per_K2=2e-6,range_delta_K=[0,10])),
                     dict(E_Pa=1e6,nu=0)])
        for order in (1,2):
            r = solve(dict(c,order=order))["traction_jumps"]
            np.testing.assert_allclose(r["largest"][0]["jump_N"],[0,0,100/12])
            self.assertAlmostEqual(r["rms_Pa"],100/np.sqrt(15))

    def test_stress_free_gradient(self):
        # A free linearly graded prism has a compatible quadratic displacement.
        from benchmarks.skew_conduction import model
        c = model(2)["structure"]
        c.update(kind="solid",traction_jump_count=1,materials=[dict(E_Pa=1e9,nu=.25,
                 principal_expansion=dict(axes=np.eye(3).tolist(),alpha_per_K=[0,0,1e-5]))],
                 delta_K=[1000*x[2] for x in c["nodes_m"]])
        self.assertLess(solve(c)["traction_jumps"]["rms_Pa"],1e-6)
        self.assertGreater(solve(dict(c,order=1))["traction_jumps"]["rms_Pa"],1)

    def test_parts(self):
        c = json.loads((Path(__file__).parents[1]/"examples/principal.json").read_text())
        r = solve(dict(c,traction_jump_count=2))["fields"]["structure"]["traction_jumps"]
        self.assertEqual(len(r["largest"]),2)
        self.assertLess(r["rms_Pa"],1e-5)
