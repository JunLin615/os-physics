import unittest

from benchmarks.panel_patch import response
from os_physics.panel_partition import solve


class Scenarios(unittest.TestCase):
    def test_same_contact_across_times(self):
        models = dict(a=dict(x=[0]*3, y=[1]*3), b=dict(x=[1]*3, y=[0]*3))
        data = dict(source="synthetic", models_K=models, observations_K=dict(x=[0, 0], y=[0, 0]))
        self.assertFalse(solve(**data)["feasible"])
        with self.assertRaises(ValueError):
            solve(**data, responses_K=models["a"])
        models["b"].pop("x")
        with self.assertRaises(ValueError):
            solve(**data)

    def test_incompatible_holdouts(self):
        table = dict(x=[0]*3, y=[0, 1, 0], z=[0, 1, 0])
        data = dict(source="synthetic", models_K={"a": table}, observations_K=dict(x=[0, 0]),
                    shared_bias_K=[-.1, .1])
        fit = solve(**data, holdouts_K=dict(y=[0, 0], z=[1, 1]))["models"]["a"]
        self.assertEqual(fit["predictions_K"]["y"], [0, 1])
        self.assertEqual(fit["predictions_K"]["z"], [0, 1])
        self.assertFalse(fit["joint_check"]["feasible"])
        with self.assertRaises(ValueError):
            solve(**data, holdouts_K=dict(x=[0, 0]))

    def test_detached_probe(self):
        def f(bead):
            return response(10, 4, (0., .5), contact_W_m2K=0, to_bead=bead)
        for s in (120., 90+5j):
            self.assertEqual(f(0)(s), 0)
            self.assertAlmostEqual(f(1)(s), .1/(s*(.00205*s+.02-.02**2/(.04+.002*s))))
        with self.assertRaises(ValueError):
            response(10, 4, (0., .5), contact_W_m2K=-1)
