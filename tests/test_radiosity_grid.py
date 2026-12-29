import unittest

import numpy as np

from benchmarks.gray_walls import model
from benchmarks.cavity import case
from os_physics import solve, assembly, _radiation


class RadiosityGrid(unittest.TestCase):
    def test_conservation(self):
        c = model()
        coarse = solve(c)["cavities"][0]
        c["cavities"][0]["subdivisions"] = 2
        fine = solve(c)["cavities"][0]
        # Radiation redistributes incident flux, leaving exact emission fixed.
        np.testing.assert_allclose(fine["emitted_W"],coarse["emitted_W"],rtol=1e-12)
        self.assertGreater(abs(fine["nodal_outward_W"][0]-coarse["nodal_outward_W"][0]),.01)
        self.assertLess(abs(fine["balance_W"]),1e-12)
        f = np.array(fine["geometry"]["view_factors"]).reshape(12,4,12,4)
        np.testing.assert_allclose(f.sum(axis=3).mean(axis=1),
                                   coarse["geometry"]["view_factors"],atol=1e-11)
        self.assertEqual(len(fine["subface_outward_W"]),48)

    def test_linearization(self):
        c = model("rays",7)
        s = c["structure"]
        x = np.asarray(s["nodes_m"])
        patch = assembly._patch_reader(x,np.asarray(s["tetrahedra"]))
        body = _radiation.cavity(x,patch,"bench",subdivisions=2,**c["cavities"][0])
        T = np.linspace(270.,390.,64)
        v = np.cos(np.arange(len(T)))
        a = body.evaluate(T+.001*v,False)[0]
        b = body.evaluate(T-.001*v,False)[0]
        np.testing.assert_allclose(body.evaluate(T,True)[2] @ v,(a-b)/.002,atol=1e-10)

    def test_storage(self):
        c = case(7)
        c["cavities"][0]["subdivisions"] = 2
        c.update(times_s=[0,10],initial_K=[300]*72,capacity_J_m3K=[1e5])
        r = solve(c)
        energy = r["intervals"][0]["cavity_J"][0]
        self.assertEqual(len(energy),24)
        self.assertAlmostEqual(sum(energy[12:]),r["intervals"][0]["sink_J"])
        self.assertAlmostEqual(sum(energy),0)
