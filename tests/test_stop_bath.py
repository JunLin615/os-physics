from unittest import TestCase

import numpy as np

from benchmarks.stop_bath import case, heating
from os_physics import solve
from os_physics.project import run


class Feedback(TestCase):
    def test_cooling(self):
        request = case()
        compliance = 1/5e8+.36/3.5e8
        load = max(np.roots([4*compliance,600*compliance+1.6e-6,-360e-6]))
        for order in (1,2):
            request["model"]["order"] = order
            result = run(request,"stop_bath")
            self.assertAlmostEqual(result["compression_N"],load)
            self.assertAlmostEqual(result["heat_W"],.05*(310-result["mean_temperature_K"]))
            self.assertLess(abs(result["result"]["fields"]["balance_W"]),1e-10)
            self.assertEqual(solve(result["result"]["case"])["temperature_K"],
                             result["result"]["fields"]["temperature_K"])
            self.assertNotIn("thermal_baths",request["model"]["thermal"])

    def test_multiple_equilibria(self):
        request = heating([1,100])
        c = 1/5e8+.36/3.5e8
        # Unloaded h=0 solution, plus two positive roots on the compressed branch.
        low,high = sorted(np.roots([10*c,500*c-22e-6,100e-6]))
        for bracket,expected in [([0,1],0),([1,100],low),([100,1000],high)]:
            result = run(dict(request,bracket_N=bracket),"stop_bath")
            self.assertAlmostEqual(result["compression_N"],expected,places=6)
        with self.assertRaisesRegex(ValueError,"sign change"):
            run(dict(request,bracket_N=[1,1000]),"stop_bath")
        request["model"]["order"] = 1
        coarse = run(request,"stop_bath")
        support = coarse["result"]["anchors"]["right"]["stop_resultant"]
        self.assertLess(support["active_area_m2"],.8*support["area_m2"])
        self.assertLess(coarse["compression_N"],low-.05)

    def test_scan(self):
        data = heating([0,1000])
        data.update(interior_N=[1,100],differences=dict(load_N=.01,bath_K=.001))
        response = run(data,"stop_bath")
        self.assertEqual(response["count"],3)
        a,b,c = [r["response"] for r in response["solutions"]]
        self.assertEqual(a["coupled_N_K"],0.)
        self.assertLess(b["coupled_N_K"],0.)
        self.assertGreater(c["coupled_N_K"],0.)
        def loads(temp):
            compliance = 1/5e8+.36/3.5e8
            return np.sort(np.roots([10*compliance,500*compliance-(.12*(temp-290)-2.6)*1e-5,100e-6]))
        np.testing.assert_allclose([b["coupled_N_K"],c["coupled_N_K"]],
                                   (loads(330.001)-loads(329.999))/.002,rtol=1e-6)
        for bad in ([1,1],[0,1],[2,1]):
            with self.assertRaisesRegex(ValueError,"interior_N"):
                run(dict(data,interior_N=bad),"stop_bath")
        wide = run(dict(heating([1,100]),differences=dict(load_N=6,bath_K=.01)),"stop_bath")
        self.assertTrue(wide["response"]["crosses_opening"])
        self.assertIsNone(wide["response"]["coupled_N_K"])
