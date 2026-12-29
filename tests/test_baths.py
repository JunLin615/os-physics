import unittest
import numpy as np

from os_physics import solve


def slab():
    mesh = solve(dict(kind="mesh", shape=[2,1,1], size_m=[1,1,1], frame="bench"))
    cells = mesh["tetrahedra"]
    solid = dict(frame="bench", nodes_m=mesh["nodes_m"], tetrahedra=cells,
                 materials=[dict(E_Pa=1e9, nu=.25)], material_ids=[0]*len(cells),
                 fixed=[3*i+j for i in mesh["node_sets"]["x-"] for j in range(3)])
    return dict(kind="assembly", structure=solid, triangles=mesh["faces"]["z-"],
                absorption=dict(frame="bench", source="dark", points_m=[[0,0,0]],
                                power_W=[0], total_W=0),
                conductivity_W_mK=[1], fixed_K={}, reference_K=300,
                observe=mesh["node_sets"]["z-"], thermal_baths=[
                    dict(faces=mesh["faces"]["x-"], h_W_m2K=2, bath_K=300),
                    dict(faces=mesh["faces"]["x+"], h_W_m2K=1, bath_K=310)])


class BathTests(unittest.TestCase):
    def test_series_resistances(self):
        case = slab()
        result = solve(case)
        # R = 1/2 + 1 + 1 = 2.5 K/W
        x = np.array(case["structure"]["nodes_m"])[:,0]
        np.testing.assert_allclose(result["temperature_K"], 302 + 4*x, rtol=1e-12)
        np.testing.assert_allclose([b["heat_W"] for b in result["thermal_baths"]], [4,-4])
        self.assertAlmostEqual(result["balance_W"], 0)

    def test_switch_and_fixed_sink(self):
        case = slab()
        n = len(case["structure"]["nodes_m"])
        case.update(initial_K=[300]*n, fixed_K={"0":300}, times_s=[0,1,3,4],
                    capacity_J_m3K=[2])
        case["thermal_baths"][1]["bath_K"] = [300,310,300]
        result = solve(case)
        rows = result["intervals"]
        self.assertAlmostEqual(rows[0]["stored_J"], 0)
        self.assertLess(rows[1]["bath_J"][1], 0)
        self.assertGreater(rows[2]["bath_J"][1], 0)
        self.assertGreater(result["sink_W"][0], 0)
        self.assertAlmostEqual(rows[-1]["sink_J"], sum(rows[-1]["bath_J"])+result["sink_W"][0])
        for row in rows:
            self.assertAlmostEqual(row["imbalance_J"], 0)

    def test_reject_invalid_boundary(self):
        for change in (dict(h_W_m2K=0), dict(bath_K=-1), dict(bath_K=[300,301])):
            case = slab()
            case["thermal_baths"][0].update(change)
            with self.assertRaises(ValueError):
                solve(case)
        case = slab()
        case["thermal_baths"] *= 2
        with self.assertRaisesRegex(ValueError, "used once"):
            solve(case)
