import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Coolant(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/coolant.json").read_text())

    def test_series(self):
        forward = solve(self.case)
        np.testing.assert_allclose(forward["temperature_K"], [292,295,294,297])
        np.testing.assert_allclose(forward["coolant_W"], [[4,6]])
        self.case["coolant_streams"][0]["nodes"] = [1,0]
        reverse = solve(self.case)
        np.testing.assert_allclose(reverse["temperature_K"], [295,293,297,295])
        np.testing.assert_allclose(reverse["coolant_W"], [[6,4]])

    def test_mixed_volumes(self):
        self.case.update(power_W=[0,0], links=[], initial_K=[300,300], capacity_J_K=[2,2],
                         times_s=[0,1,3], integrator="sparse_exponential", path_energy=True)
        result = solve(self.case)
        for t, row in zip([1,3],result["history_K"][1:]):
            np.testing.assert_allclose(row, 290+10*np.exp(-t)*np.array([1,1+t]), atol=1e-10, rtol=0)
        for row in result["intervals"]:
            self.assertAlmostEqual(sum(row["coolant_J"][0]),-row["stored_J"])
            np.testing.assert_allclose(row["paths"]["imbalance_J"], 0, atol=1e-12)
        self.case.update(integrator="backward_euler")
        self.case["coolant_streams"][0]["inlet_K"] = [290,310]
        run = solve(self.case)
        np.testing.assert_allclose(run["history_K"][1], [295,297.5])
        np.testing.assert_allclose(run["temperature_K"], [305,302.5])
        np.testing.assert_allclose(run["coolant_W"], [[-10,-5]])

    def test_mixing(self):
        branch = dict(nodes=[1],capacity_rate_W_K=1,inlet_K=302,source="synthetic")
        self.case["coolant_streams"].append(branch)
        result = solve(self.case)
        self.assertAlmostEqual(result["temperature_K"][1], (2*292+302+6)/3)
        self.assertAlmostEqual(sum(map(sum, result["coolant_W"])), 10)

    def test_limits(self):
        for patch in (dict(nodes=[]), dict(nodes=[0,0]),dict(inlet_K=[290]),
                      dict(capacity_rate_W_K=0), dict(source="")):
            with self.assertRaisesRegex(ValueError,"coolant"):
                solve(dict(self.case,coolant_streams=[dict(self.case["coolant_streams"][0],**patch)]))
        with self.assertRaisesRegex(ValueError,"sparse_exponential"):
            solve(dict(self.case, times_s=[0,1], integrator="exponential"))

    def test_moving_inlet(self):
        from os_physics.sliding_study import compare
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
        stream = dict(nodes=[2,3,4], capacity_rate_W_K=.001,
                      inlet_K=[290,300,310], source="synthetic")
        stream["capacity_rate_W_K"] = [.001,0,.001]
        case["network"].update(fixed_K={str(i):300 for i in range(5)},
                               coolant_streams=[stream])
        run = compare(case)
        for mode in ("coarse","fine"):
            self.assertAlmostEqual(run[mode]["energy"]["environment_J"], -.005)

    def test_auxiliary_balance(self):
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
        network = case["network"]
        network["power_W"].append(0)
        network["capacity_J_K"].append(.002)
        network["initial_K"].append(300)
        network.update(path_energy=True, links=[[0,5,.006]],
                       coolant_streams=[dict(nodes=[5], source="synthetic",
                                             inlet_K=300, capacity_rate_W_K=.005)])
        for row in case["thermal_closure_m_K"]:
            row.append(0)
        fb = solve(case)["thermal_feedback"]
        self.assertEqual(fb["status"], "converged")
        result = fb["replay"]
        for step, heat in zip(result["history"],result["thermal"]["intervals"]):
            groups = step["side_energy"]
            aux = groups["auxiliary"]
            self.assertEqual(aux["input_J"], 0)
            self.assertAlmostEqual(aux["stored_J"]+heat["coolant_J"][0][0],heat["paths"]["link_J"][0])
            self.assertAlmostEqual(sum(g["exported_J"] for g in groups.values()), 0)
            self.assertAlmostEqual(groups["b"]["exported_J"], -sum(step["contact_J"]))
        del case["contact_W_K"]
        self.assertEqual(solve(case)["thermal_feedback"]["status"], "converged")

    def test_missing_pad_nodes(self):
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
        case["network"]["power_W"].pop()
        with self.assertRaisesRegex(ValueError,"all B nodes"):
            solve(case)

    def test_stall_restart(self):
        self.case.update(power_W=[2,0], links=[], times_s=[0,1,2,3], initial_K=[300,300],
                         capacity_J_K=[2,2])
        self.case["coolant_streams"][0].update(capacity_rate_W_K=[0,0,2], inlet_K=300)
        for method in ("backward_euler","sparse_exponential"):
            result = solve(dict(self.case,integrator=method))
            np.testing.assert_allclose(result["history_K"][2], [302,300])
            np.testing.assert_allclose(result["intervals"][1]["coolant_J"], [[0,0]])
            expected = [301.5,300.75] if method=="backward_euler" else [301+np.exp(-1),301]
            np.testing.assert_allclose(result["temperature_K"], expected, atol=1e-11,rtol=0)
            for item in result["intervals"]:
                self.assertAlmostEqual(item["stored_J"]+sum(item["coolant_J"][0]), 2.)

    def test_flow_swap_unchanged_diagonal(self):
        self.case.update(power_W=[0,0], links=[], times_s=[0,1,2], initial_K=[300,300],
                         capacity_J_K=[2,2])
        first = self.case["coolant_streams"][0]
        first.update(capacity_rate_W_K=[2,0])
        self.case["coolant_streams"].append(dict(first,nodes=[1,0],capacity_rate_W_K=[0,2]))
        for method in ("backward_euler","sparse_exponential"):
            run = solve(dict(self.case,integrator=method))
            t = run["history_K"][1]
            a,b = t[0]-290, t[1]-290
            expected = ([(a+b/2)/2,b/2] if method=="backward_euler" else
                        [(a+b)*np.exp(-1), b*np.exp(-1)])
            np.testing.assert_allclose(np.array(run["temperature_K"])-290,expected,atol=1e-11,rtol=0)
