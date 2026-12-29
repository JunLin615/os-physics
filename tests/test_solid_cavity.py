from itertools import combinations_with_replacement
import unittest

import numpy as np

from benchmarks.cavity import case
from os_physics import solve
from os_physics.thermal import SIGMA
from os_physics import assembly, _radiation


class Cavity(unittest.TestCase):
    def setUp(self):
        self.model = case(7)

    def test_emission(self):
        r = solve(self.model)
        c = r["cavities"][0]
        self.assertAlmostEqual(sum(r["sink_W"]),1)
        self.assertAlmostEqual(sum(c["outward_W"][:12]),-1)
        self.assertAlmostEqual(sum(c["nodal_outward_W"]),0)
        # A convex insert sees only black walls. Every degree-4 monomial
        # after multinomial expansion contributes the same factor 1/15.
        t = np.array(r["temperature_K"])
        for face,watts in zip(self.model["cavities"][0]["faces"][12:],c["outward_W"][12:]):
            t4 = sum(np.prod(q) for q in combinations_with_replacement(t[face],4))/15
            self.assertAlmostEqual(watts,.6*SIGMA*.05**2/2*(t4-300**4),places=10)

    def test_storage(self):
        self.model.update(times_s=[0,10,30],power_scale=[1,0],initial_K=[300]*72,capacity_J_m3K=[1e5])
        r = solve(self.model)
        for audit in r["intervals"]:
            watts_s = audit["cavity_J"][0]
            self.assertAlmostEqual(sum(watts_s),0)
            self.assertAlmostEqual(audit["sink_J"],sum(watts_s[12:]))
            self.assertAlmostEqual(audit["imbalance_J"],0)
        self.assertGreater(r["intervals"][-1]["sink_J"],0)

    def test_tangent(self):
        s = self.model["structure"]
        x = np.array(s["nodes_m"])
        patch = assembly._patch_reader(x,np.array(s["tetrahedra"]))
        spec = self.model["cavities"][0]
        spec["emissivity"] = .4
        c = _radiation.Cavity(x,patch,"bench",**spec)
        t = np.linspace(280.,400.,72)
        d = np.cos(np.arange(72))
        derivative = c.evaluate(t,True)[2] @ d
        fd = (c.evaluate(t+.001*d,False)[0]-c.evaluate(t-.001*d,False)[0])/.002
        np.testing.assert_allclose(fd,derivative,atol=1e-10)

    def test_gray_walls(self):
        from benchmarks.gray_walls import model, reference
        c = model()
        wall = solve(c)["cavities"][0]
        emitted, absorbed, local = reference(c,wall["geometry"])
        for key, expected in (("emitted_W",emitted),("absorbed_W",absorbed),
                              ("outward_W",emitted-absorbed),("nodal_outward_W",local)):
            np.testing.assert_allclose(wall[key], expected, atol=1e-11, rtol=0)

    def test_double_count(self):
        face = self.model["cavities"][0]["faces"][0]
        self.model["radiation"] = [dict(faces=[face],surroundings_K=300,emissivity=.5)]
        with self.assertRaisesRegex(ValueError,"used once"):
            solve(self.model)
