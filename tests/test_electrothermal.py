import json
import unittest
import numpy as np
from benchmarks.heater_feedback import study
from os_physics import solve
from os_physics.project import run


class Feedback(unittest.TestCase):
    def test_thermostat(self):
        request = study()
        case = solve(request["case"])["case"]
        case["fixed_K"] = {str(i): 310 for i in range(len(case["structure"]["nodes_m"]))}
        request.update(case=case, coefficient_per_K=[.004])
        result = run(request, "electrothermal")
        self.assertAlmostEqual(result["iterations"][-1]["power_W"], 1/1.04)
        self.assertEqual(result["result"], json.loads(json.dumps(solve(result["resolved_case"]))))

    def test_nonuniform(self):
        request = study()
        result = run(request, "electrothermal")
        self.assertNotIn("cell_resistivity_factor",
                         request["case"]["thermal"]["additional_sources"]["trace"]["joule"])
        fields = result["result"]["fields"]
        self.assertLess(result["iterations"][-1]["mismatch_K"], 1e-7)
        self.assertLess(result["iterations"][-1]["power_W"], 1.)
        self.assertAlmostEqual(fields["balance_W"], 0)
        electric = fields["additional_projections"]["trace"]
        self.assertAlmostEqual(electric["balance_W"], 0)
        cells = result["result"]["case"]["structure"]["tetrahedra"]
        temp = np.array(fields["temperature_K"])[cells].mean(axis=1)
        density = np.array(electric["current_density_A_m2"])
        rho = (1+.004*(temp-300))/2000
        expected = rho*np.sum(density**2, axis=1)*2e-7/len(cells)
        np.testing.assert_allclose(expected, electric["cell_power_W"], rtol=1e-9)
        self.assertEqual(result["result"], json.loads(json.dumps(solve(result["resolved_case"]))))

    def test_failures(self):
        for update in (dict(range_K=[299, 301]), dict(coefficient_per_K={"film": -.05}),
                       dict(coefficient_per_K={}), dict(relaxation=0)):
            with self.assertRaises(ValueError):
                run(dict(study(), **update), "electrothermal")
        with self.assertRaisesRegex(RuntimeError, "unresolved"):
            run(dict(study(), max_iterations=1), "electrothermal")
