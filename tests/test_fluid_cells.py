import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import solid_loop


def channel():
    job = solid_loop.example()
    job.update(interfaces=[], jackets=[], heaters=[])
    del job["bodies"]["plate"]
    job["bodies"]["base"] = dict(
        initial_K=[300]*48, grid=dict(shape=[4, 4, 3], spacing_m=[.01]*3,
                                     k_W_mK=10, capacity_J_m3K=1e6, generation_W_m3=1e6),
        fluid_cells=[dict(cells=[21, 22], node=0, h_W_m2K=2000, k_W_mK=1),
                     dict(cells=[26], node=1, h_W_m2K=1000, k_W_mK=2)])
    job["network"].update(initial_K=[300, 298], capacity_J_K=[8, 4])
    job["cooling"]["branches"][0]["nodes"] = [0, 1]
    return job


class FluidCells(unittest.TestCase):
    def test_l_bend(self):
        result = solid_loop.solve(**channel())
        json.dumps(result, allow_nan=False)
        base = result["bodies"]["base"]
        self.assertAlmostEqual(base["removed_m3"], 3e-6, places=16)
        self.assertEqual(result["auxiliary_offset"], 45)
        self.assertAlmostEqual(result["totals"]["input_J"], 90)
        self.assertAlmostEqual(result["totals"]["imbalance_J"], 0., places=9)
        np.testing.assert_allclose([s["area_m2"] for s in result["surfaces"]], [.0009, .0005])
        self.assertEqual(len(base["fluid_links"]), 1)
        self.assertAlmostEqual(base["fluid_links"][0]["conductance_W_K"], 1/75)

        # Assemble a dense matrix in Cartesian order, collapsing the first
        # two liquid volumes. Use a different ordering from the solver.
        ids = np.arange(48)
        ids[22] = 21
        ids[47] = 22
        cap = np.ones(47)
        cap[[21, 26]] = [8, 4]
        power = np.ones(47)
        power[[21, 26]] = 0
        laplace = np.zeros((47, 47))
        for a in range(48):
            for b in range(a+1, 48):
                if (a//16 == b//16 and b-a == 4 or
                        a//4 == b//4 and b-a == 1 or b-a == 16):
                    i, j = ids[[a, b]]
                    if i == j:
                        continue
                    wet = {i, j} & {21, 26}
                    g = 1/75 if len(wet) == 2 else 1/15 if 26 in wet else .1
                    laplace[i, i] += g
                    laplace[j, j] += g
                    laplace[i, j] -= g
                    laplace[j, i] -= g
        t = np.full(47, 300.)
        t[26] = 298.
        for index, dt in enumerate((.5, .5, 1.)):
            matrix = laplace + np.diag(cap/dt)
            rhs = power + cap/dt*t
            inlet, outlet = (21, 26) if index == 0 else (26, 21)
            rhs[inlet] += 300 if index == 0 else 299
            matrix[inlet, inlet] += 1
            matrix[outlet, outlet] += 1
            matrix[outlet, inlet] -= 1
            t = np.linalg.solve(matrix, rhs)
            actual = np.array(result["history_K"][index+1])[base["cell_nodes"]]
            np.testing.assert_allclose(actual, t[ids], rtol=0, atol=1e-9)
            self.assertAlmostEqual(result["steps"][index]["thermal"]["link_W"][0],
                                   (t[21]-t[26])/75)
        np.testing.assert_allclose(base["temperature_K"], t[ids], rtol=0, atol=1e-9)

    def test_table_contact_restart(self):
        job = channel()
        grid = job["bodies"]["base"]["grid"]
        grid.update(contacts=[[46, 47, .01]])
        job["heaters"] = [dict(face=["base", "z+"], power_W=[3, 1])]
        expected = solid_loop.solve(**job)
        del grid["k_W_mK"], grid["capacity_J_m3K"]
        grid["materials"] = dict(all=dict(nodes=list(range(48)), density_kg_m3=2000,
            k_W_mK=dict(source="synthetic", csv_text="T_K,k_W_mK\n290,10\n310,10"),
            cp_J_kgK=dict(source="synthetic", csv_text="T_K,cp_J_kgK\n290,500\n310,500")))
        with TemporaryDirectory() as root:
            path = Path(root)/"steps"
            spec = dict(source="synthetic", revision="test")
            first = solid_loop.stream(path, job, **spec, budget=1)
            last = solid_loop.stream(path, job, **spec, resume=True)
            np.testing.assert_allclose(first["temperature_K"], expected["history_K"][1],
                                       rtol=0, atol=1e-9)
            np.testing.assert_allclose(last["temperature_K"], expected["temperature_K"],
                                       rtol=0, atol=1e-9)
            self.assertAlmostEqual(last["totals"]["input_J"], 94.)
            self.assertEqual(last["heaters"][0]["nodes"], [29+x+4*y for x in range(4) for y in range(4)])

    def test_invalid(self):
        for cell in (0, 21, 47, 48, -1):
            job = channel()
            job["bodies"]["base"]["fluid_cells"][1]["cells"] = [cell]
            with self.assertRaisesRegex(ValueError, "fluid cells"):
                solid_loop.solve(**job)
        job = channel()
        job["bodies"]["base"]["grid"]["contacts"] = [[20, 21, .01]]
        with self.assertRaisesRegex(ValueError, "contacts"):
            solid_loop.solve(**job)
