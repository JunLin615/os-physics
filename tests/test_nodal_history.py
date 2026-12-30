"""Nodal actuation on a stationary or accelerating base."""
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.base_response import history, sparse_history


def case(name):
    return json.loads((Path(__file__).parents[1]/"studies"/name).read_text())


class NodalHistory(unittest.TestCase):
    def test_force_only(self):
        data = case("base_pulse.json")
        del data["base_m_s2"]
        data.update(mass_per_s=0., stiffness_s=0.,
                    nodal_loads=dict(nodes=[3], forces_N=[[[0., 0., 2.]]]*len(data["times_s"])))
        out = history(**data)
        t = np.asarray(out["times_s"])
        expected = 2*(1-np.cos(np.sqrt(12000)*t))/240000
        np.testing.assert_allclose(np.array(out["relative_m"])[:, 3, 2], expected, atol=1e-17)
        for solver, options in ((history, {}), (sparse_history, dict(observe=[3]))):
            result = solver(**data, **options)
            self.assertAlmostEqual(result["absolute_accel_m_s2"][0][-1][2], .1)
            cancel = solver(**data, **options, base_m_s2=[[0, 0, .04]]*len(t))
            np.testing.assert_allclose(cancel["relative_m"], 0, atol=1.e-18)

    def test_two_locations(self):
        data = case("nodal_history.json")
        forces = data.pop("nodal_loads")
        for solver, options in ((history, {}), (sparse_history, dict(observe=[3, 4]))):
            together = solver(**data, **options, nodal_loads=forces)
            parts = [solver(**data, **options, nodal_loads=dict(
                nodes=[node], forces_N=[[row[i]] for row in forces["forces_N"]]))
                     for i, node in enumerate(forces["nodes"])]
            np.testing.assert_allclose(together["relative_m"],
                                       np.add(*(x["relative_m"] for x in parts)), atol=1e-17)
            self.assertGreater(min(together["cell_stress"]["sampled_peak_Pa"]), 0.)
            if options:
                self.assertGreater(together["work_J"][-1], 0.)
                self.assertLess(max(abs(np.array(together["imbalance_J"]))), 1e-16)

    def test_inserted_log_knots_and_tail(self):
        data = request()
        probe = data["relative_probes"]["side"]
        del probe["log"]
        probe["truncation_bound"] = True
        data["nodal_loads"] = dict(nodes=[3], forces_N=[[[0, 0, 0]], [[0, 0, 500]]])
        full = history(**data)
        applied = np.asarray(full["nodal_loads"]["forces_N"])[:, 0, 2]
        self.assertGreater(len(applied), 2)
        np.testing.assert_allclose(applied, np.array(full["times_s"])*5000)
        # Leave just the force drive to exercise the omitted axial mode.
        del data["acceleration_logs"]
        def row(count):
            return history(**data, count=count)["relative_probes"]["side"]["candidates"][0]
        a, b = row(2), row(3)
        err = abs(np.subtract(a["predicted_m"], b["predicted_m"]))
        self.assertTrue(np.all(err > 0))
        self.assertTrue(np.all(err <= a["truncation"]["bound_m"]))

    def test_invalid(self):
        data = case("nodal_history.json")
        spec = data.pop("nodal_loads")
        for nodes in ([3, 3], [3, 5], [0, 4], [3]):
            with self.assertRaisesRegex(ValueError, "nodal_loads"):
                history(**data, nodal_loads=dict(spec, nodes=nodes))
