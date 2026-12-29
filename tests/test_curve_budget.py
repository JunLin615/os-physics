from copy import deepcopy
import io
import unittest

import numpy as np
from benchmarks.curve_budget import case
from benchmarks.aluminum_mount import case as assembly
from os_physics import solve


def perturbed(request, shift, step):
    # Refit the modified CSV and solve the 3D mount without the analytical coupon code.
    table = dict(request)
    runs = table.pop("restraint")
    rows = np.loadtxt(io.StringIO(table["csv_text"]), delimiter=",", skiprows=1)
    for j, key in enumerate(("table_K", "E_Pa", "length_ratio")):
        rows[:, j] += step*np.asarray(shift.get(key, 0))
    table["csv_text"] = "T_K,E_Pa,length_ratio\n"+"\n".join(",".join(map(str, row)) for row in rows)
    material = solve(table)["mechanics"]["assembly_material"]
    forces = []
    for i in range(2):
        model = assembly(*(runs[k][i]+step*shift.get(k, [0,0])[i] for k in ("mount_K", "final_K")))
        model["structure"]["materials"] = [material]
        reactions = solve(model)["structure"]["reaction_N"]
        forces.append(sum(reactions[j][0] for j in model["observe"]))
    return np.array(forces)


class Budget(unittest.TestCase):
    def test_loadings(self):
        request = case(abscissa=True)
        saved = deepcopy(request)
        result = solve(request)["restraint"]
        self.assertEqual(request, saved)
        np.testing.assert_allclose(result["reaction_N"], perturbed(request, {}, 0), atol=1e-8)
        cov = np.zeros((2,2))
        for key, source in request["restraint"]["sources"].items():
            step = .01 if key == "point" else .05
            diff = (perturbed(request, source, step)-perturbed(request, source, -step))/(2*step)
            np.testing.assert_allclose(result["shared_N"][key], diff, atol=2e-7)
            cov += np.outer(diff, diff)
        np.testing.assert_allclose(result["covariance_N2"], cov, atol=1e-5)
        np.testing.assert_allclose(result["shared_N"]["common"], 0, atol=1e-9)

    def test_scale_cancellation(self):
        request = case()
        request["restraint"]["sources"] = dict(scale=dict(
            table_K=[.005*t for t in range(80,121,5)], mount_K=[.465,.535], final_K=[.585,.415]))
        np.testing.assert_allclose(solve(request)["restraint"]["std_N"], 0, atol=1e-8)

    def test_cancellation(self):
        request = case()
        request["restraint"].update(final_K=[93,107], sources=dict(
            bias=dict(mount_K=[.1,.2], final_K=[.1,.2]), mod=dict(E_Pa=[1e9]*9)))
        result = solve(request)["restraint"]
        self.assertEqual(result["reaction_N"], [0,0])
        self.assertEqual(result["std_N"], [0,0])

    def test_invalid(self):
        for update in (dict(area_m2=[1,0]),dict(mount_K=[79,90]),dict(final_K=[90]),
                       dict(sources={}),dict(sources={"x":{"E_Pa":[1]*8}}),
                       dict(sources={"x":{"T_K":[1]*9}}),dict(sources={"x":{"final_K":[True,0]}})):
            request = case()
            request["restraint"].update(update)
            with self.assertRaises(ValueError):
                solve(request)
