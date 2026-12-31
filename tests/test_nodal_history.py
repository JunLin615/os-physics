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
        for nodes in ([3, 3], [3, 5], [-1, 4], [3]):
            with self.assertRaisesRegex(ValueError, "nodal_loads"):
                history(**data, nodal_loads=dict(spec, nodes=nodes))

    def test_support_force_and_moment(self):
        data = case("base_pulse.json")
        data["nodal_loads"] = dict(nodes=[2, 3, 0],
                                    forces_N=[[[4, 1, -2], [0, 0, 2], [0, 1, 0]]]*len(data["times_s"]))
        for solver, options in ((history, {}), (sparse_history, dict(observe=[3]))):
            out = solver(**data, **options)
            r = out["support_reactions"]
            self.assertEqual(r["nodes"], [0, 1, 2])
            self.assertFalse(r["truncated"])
            # A single 200 kg tetrahedron. Each fixed row sums to 50 kg
            # and couples to the axial DOF through 10 kg. With axial strain
            # u, Poisson stresses give transverse corner forces ±80000 u.
            base = np.array(data["base_m_s2"])[:, 2]
            u = np.array(out["relative_m"])[:, -1, 2]
            v = np.array(out["relative_velocity_m_s"])[:, -1, 2]
            az = np.array(out["absolute_accel_m_s2"])[:, -1, 2]
            axial = 50*base + 10*(az-base+2*v)
            p = 80000*(u+.0002*v)
            expected = np.zeros((len(u), 3, 3))
            expected[:, :, 2] = axial[:, None]
            expected[:, 0, :] -= np.column_stack([p, p, 3*p])
            expected[:, 1, 0] += p
            expected[:, 2, 1] += p
            expected[:, 2] -= [4, 1, -2]
            expected[:, 0] -= [0, 1, 0]
            np.testing.assert_allclose(r["forces_N"], expected, atol=1e-12)
            np.testing.assert_allclose(r["resultant_N"], expected.sum(axis=1), atol=1e-12)
            np.testing.assert_allclose(r["moment_Nm"],
                                       np.column_stack([axial+2, -axial, 4+0*u]), atol=1e-12)
            selected = solver(**data, **options, support_nodes=[2, 0])["support_reactions"]
            np.testing.assert_allclose(selected["forces_N"], expected[:, [2, 0]], atol=1e-12)
            np.testing.assert_allclose(selected["resultant_N"], expected[:, [2, 0]].sum(axis=1),
                                       atol=1e-12)

    def test_mixed_constraint(self):
        data = case("base_pulse.json")
        data["structure"]["fixed"].append(9)
        for solver, options in ((history, {}), (sparse_history, dict(observe=[1]))):
            def run(f):
                return solver(**data, **options, support_nodes=[3], nodal_loads=dict(
                    nodes=[3], forces_N=[[[f, 0, 1]]]*len(data["times_s"])))
            loaded, plain = run(3.), run(0.)
            for key in ("relative_m", "strain_J", "relative_kinetic_J"):
                self.assertEqual(loaded[key], plain[key])
            r = loaded["support_reactions"]
            self.assertEqual(r["fixed_xyz"], [[True, False, False]])
            self.assertEqual(r["forces_N"], [[[-3, 0, 0]]]*len(data["times_s"]))
            if options:
                self.assertEqual(loaded["work_J"], plain["work_J"])
        self.assertTrue(history(**data, count=1, support_nodes=[3])["support_reactions"]["truncated"])
        for ids in ([], [0, 0], [-1], [4]):
            with self.assertRaisesRegex(ValueError, "support_nodes"):
                history(**data, support_nodes=ids)
        with self.assertRaisesRegex(ValueError, "support_nodes"):
            history(**case("base_pulse.json"), support_nodes=[3])
