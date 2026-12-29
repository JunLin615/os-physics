import unittest

import numpy as np

from benchmarks.fixture_sign import case, evaluate, free_range
from os_physics import solve


class Fixture(unittest.TestCase):
    def test_free_field(self):
        for pin,top,bottom in ((14,300.1,300.),(16,300.1,300.),(18,300.3,300.2),(14,299.9,300.)):
            model = case(pin,top,bottom)
            data = solve(model)
            x,y,z = np.asarray(model["structure"]["nodes_m"]).T
            # Compatible quadratic displacement with three non-collinear pins.
            g = (top-bottom)/.004
            expected = 2e-5*((bottom-300.)*z + .5*g*(z*z-x*x-y*y+x*pin*.001+y*.008))
            u = np.asarray(data["structure"]["displacement_m"])
            np.testing.assert_allclose(u[:,2],expected,atol=1e-16)

    def test_mesh_and_stop(self):
        first = evaluate(order=1,pin_mm=16,layers=2)
        self.assertLess(first["tilt_rad"],-2e-7)
        self.assertLess(first["temperature_error_K"],1e-10)
        released = evaluate(gap_nm=40.)
        self.assertEqual(released["stop_N"],0.)
        self.assertAlmostEqual(released["tilt_rad"]*1e6,.5)
        closed = evaluate(gap_nm=0.)
        self.assertGreater(closed["stop_N"],.07)
        self.assertLess(closed["tilt_rad"],0.)

    def test_independent_errors(self):
        self.assertEqual(free_range(14,300.1,300.,1,.04)["sign"],"positive")
        self.assertEqual(free_range(14,300.1,300.,1,.05)["sign"],"unresolved")
        self.assertEqual(free_range(18,300.1,300.,1,.04)["sign"],"negative")
        np.testing.assert_allclose(free_range(14,300.1,300.,0,.06)["range_rad"],[-1e-7,1.1e-6])
        with self.assertRaises(ValueError):
            free_range(14,300.1,300.,0,1)
