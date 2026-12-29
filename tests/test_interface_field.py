import unittest

import numpy as np

from benchmarks.interface import slabs
from os_physics import solve


class Graded(unittest.TestCase):
    def test_first_moment(self):
        for n,m in ((1,1),(2,3),(3,2)):
            case = slabs(n,m)
            interface = case["thermal_interfaces"][0]
            interface.update(gradient_W_m3K=[0,1e5,0], origin_m=[.01,0,0])
            y = np.array(case["structure"]["nodes_m"])[:,1]/.01
            split = 2*(n+1)**2
            case["fixed_K"] = {str(i): 300+(10+20*s if i < split else 0)
                               for i,s in enumerate(y)}
            report = solve(case)["thermal_interfaces"][0]
            # h = 1000*(1+y), jump = 10*(1+2y), y normalized.
            # Integral y*(1+3y+2y²) requires exact cubic quadrature.
            np.testing.assert_allclose(report["sample_h_W_m2K"],
                                       1000+1e5*np.array(report["sample_m"])[:,1])
            self.assertAlmostEqual(report["integrated_W_K"],.15)
            self.assertAlmostEqual(report["heat_W"],1+1.5+2/3)
            self.assertAlmostEqual(report["mean_jump_K"],20)
            for key,sign in (("a",1),("b",-1)):
                side = report[key]
                self.assertAlmostEqual(y[side["nodes"]] @ side["outward_W"],sign*2)
            self.assertAlmostEqual(sum(report["sample_W"]),report["heat_W"])

    def test_invalid(self):
        case = slabs()
        interface = case["thermal_interfaces"][0]
        interface["gradient_W_m3K"] = [0,-2e5,0]
        with self.assertRaisesRegex(ValueError,"together"):
            solve(case)
        interface["origin_m"] = [0,0,0]
        with self.assertRaisesRegex(ValueError,"nonpositive"):
            solve(case)
