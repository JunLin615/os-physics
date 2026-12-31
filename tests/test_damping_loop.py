import unittest

import numpy as np

from os_physics import damping_loop, examples, project


class DampingLoop(unittest.TestCase):
    def test_transfer(self):
        job = examples.load("analysis/mount_supports")
        loop = examples.load("analysis/thermal_loop")
        v = job["vibration"]
        v["transient"]["heat"]["damping_fraction"] = .8
        v["damping_loop"] = dict(circuit=loop, body_nodes=dict(hot=0, cold=1))
        result = project.run(job, "import_contact")["vibration"]
        mapped = result["damping_loop"]
        q = result["pulse_heat"]["damping_J"]
        self.assertGreater(q, 0)
        self.assertAlmostEqual(sum(mapped["body_J"].values()), q, places=17)
        self.assertAlmostEqual(mapped["result"]["totals"]["input_J"], 3+q, places=14)
        self.assertEqual(loop["network"]["extra_power_W"][0][0], 4)

    def test_partial_window_and_shared_node(self):
        loop = examples.load("analysis/thermal_loop")
        bodies = dict(a=dict(node_offset=0, node_tags=[1]), b=dict(node_offset=1, node_tags=[1]))
        case = dict(structure=dict(frame="bench", nodes_m=[[0]*3]*2), metadata=dict(bodies=bodies))
        rows = [dict(time_s=.5), dict(time_s=1.5, heat=dict(
            damping_nodal_J=[1, 2], dashpot_nodal_J=[0, 1]))]
        r = damping_loop.solve(case, rows, circuit=loop, body_nodes=dict(a=1, b=1))
        np.testing.assert_allclose(r["deposited_J"], [[0,1,0,0,0], [0,3,0,0,0]])
        self.assertAlmostEqual(r["result"]["totals"]["input_J"], 7.)
        self.assertAlmostEqual(r["result"]["totals"]["stored_J"], 7., places=11)
        with self.assertRaisesRegex(ValueError, "solid node"):
            damping_loop.solve(case, rows, circuit=loop, body_nodes=dict(a=2, b=0))
        rows[1]["time_s"] = 3.
        with self.assertRaisesRegex(ValueError, "span"):
            damping_loop.solve(case, rows, circuit=loop, body_nodes=dict(a=1, b=1))
