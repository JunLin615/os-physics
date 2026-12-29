import unittest
import json
from pathlib import Path

import numpy as np

from os_physics import solve


class FluxJump(unittest.TestCase):
    def test_signed_mismatch_with_reversal(self):
        nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]]
        s = dict(nodes_m=nodes, tetrahedra=[[0,1,2,3],[0,2,1,4]], frame="bench",
                 materials=[dict(E_Pa=7e10, nu=.2)]*2, material_ids=[0,1], fixed=[0,1,2,4,5,8])
        m = dict(kind="assembly", structure=s, conductivity_W_mK=[2,3],
                 conductivity_law=dict(reference_K=[300]*2, slope_W_mK2=[.2,0],
                                       range_K=[[295,320]]*2),
                 fixed_K={str(i):300+10*x+2*z for i,(x,_,z) in enumerate(nodes)},
                 absorption=None, triangles=[], observe=[0,1,2], reference_K=300, flux_jump_count=3)
        report = solve(m)["flux_jumps"]
        self.assertEqual(report["count"],1)
        face, = report["largest"]
        np.testing.assert_allclose(face["normal"],[0,0,-1])
        np.testing.assert_allclose(face["vertex_jump_W_m2"],[-2,2,-2])
        self.assertAlmostEqual(face["jump_W"],-1/3)
        self.assertAlmostEqual(report["rms_W_m2"],np.sqrt(4/3))

    def test_equal_traces_despite_unequal_cell_means(self):
        m = json.loads((Path(__file__).parents[1]/"examples/directional.json").read_text())
        m["thermal"]["flux_jump_count"] = 2
        report = solve(m)["fields"]["flux_jumps"]
        self.assertEqual(report["count"],152)
        self.assertEqual(len(report["largest"]),2)
        self.assertLess(report["largest"][0]["rms_W_m2"],1e-6)

    def test_no_interior_face(self):
        m = json.loads((Path(__file__).parents[1]/"examples/assembly-pulse.json").read_text())
        self.assertNotIn("flux_jumps",solve(m))
        self.assertIsNone(solve(dict(m,flux_jump_count=1))["flux_jumps"]["rms_W_m2"])
        with self.assertRaisesRegex(ValueError,"flux_jump_count"):
            solve(dict(m,flux_jump_count=True))

    def test_snapshot_values(self):
        from benchmarks.conductivity import slab
        m = slab(1)
        m.update(flux_jump_count=1, snapshot_indices=[0,1], times_s=[0,1],
                 initial_K=[300]*8, capacity_J_m3K=[1e6])
        r = solve(m)
        self.assertLess(r["snapshots"][0]["flux_jumps"]["rms_W_m2"],1e-8)
        self.assertGreater(r["flux_jumps"]["rms_W_m2"],1.)
        self.assertEqual(r["snapshots"][1]["flux_jumps"],r["flux_jumps"])
