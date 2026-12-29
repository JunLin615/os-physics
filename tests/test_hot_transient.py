from unittest import TestCase
from scipy.integrate import solve_ivp

from benchmarks.hot_transient import model, exact
from os_physics import solve


class HotShoe(TestCase):
    def test_continuous(self):
        # Integrate the node balance directly including changes of active set.
        def rate(t,y):
            force = max(0.,(.12e-6*(10+y[0])-2.6e-6)/(1/5e8+.36/3.5e8))
            return [.05*(10-y[0])+.001*force*(30-y[0])]
        for initial in (10,11.75,12,29):
            solution = solve_ivp(rate,(0,10),[initial],rtol=1e-11,atol=1e-12,max_step=.05)
            self.assertAlmostEqual(exact(initial,10)["rise_K"],solution.y[0,-1],places=7)

    def test_ambiguous_step(self):
        case = model(12,10,1)
        case["thermal"]["stop_feedback"]["interior_N"] = [1,100]
        with self.assertRaisesRegex(ValueError,"multiple roots"):
            solve(case)
        case["thermal"]["times_s"] = [i*1.25 for i in range(9)]
        rows = solve(case)["fields"]["intervals"]
        load = rows[-1]["stop_feedback"]["compression_N"]
        self.assertAlmostEqual(load,639.41588,places=4)
        self.assertLess(abs(load-exact(12,10)["compression_N"]),30)
