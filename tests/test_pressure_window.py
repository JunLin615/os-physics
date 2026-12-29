import unittest
from benchmarks.pressure_window import request
from os_physics import solve
from os_physics.project import run


class Pressure(unittest.TestCase):
    def test_plane_strain(self):
        data = request(1e-11)
        locked = data["comparison"]["model"]
        result = solve(locked)
        for xy, row in zip(result["xy_m"], result["samples"]):
            expected = 7e10*2e-5*2000*xy[0]/3
            self.assertAlmostEqual(row["mean_pressure_Pa"]/expected, 1.)
        self.assertAlmostEqual(result["readout"]["pressure"]["angle_rad"][0]*1e6,
                               1e6*.004*1e-11*7e10*2e-5*2000/3)
        for row in solve(data["model"])["samples"]:
            self.assertLess(abs(row["mean_pressure_Pa"]),1e-5)

    def test_uniform_p1_p2(self):
        model = request(1e-11)["comparison"]["model"]
        model["case"]["thermal"]["fixed_K"] = dict(x=310,hot=310)
        for order in (1,2):
            model["case"]["order"] = order
            row = solve(model)["samples"][0]
            self.assertAlmostEqual(row["mean_pressure_Pa"]/1e6,14/3)

    def test_limits(self):
        model = request(1e-11)["comparison"]["model"]
        model["pressure_optic"]["range_Pa"] = [0,1e5]
        with self.assertRaisesRegex(ValueError, "range_Pa"):
            solve(model)
        model["xy_m"][1] = [.005,.005]
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            solve(model)

    def test_decision(self):
        for c, p in [(-1e-11,.75), (1e-11,0.)]:
            result = run(request(c),"ensemble")["comparison"]["effects"][0]
            self.assertAlmostEqual(result["exceed_a"],.25)
            self.assertAlmostEqual(result["exceed_b"],p)
