import math
import unittest
import numpy as np

from benchmarks.solid_gauge import case
from os_physics.patch_motion import strain


class Response(unittest.TestCase):
    def test_triangle(self):
        data = case(1)
        data.update(times_s=[0,1,2], window_s=[.5,2], readout=dict(tau_s=1))
        for key in ("displacement_m", "mid_displacement_m"):
            data[key].append(data[key][0])
        for sign in (1,-1):
            r = strain(**data)["readout"]
            lag = math.log(2-math.exp(-1))
            peak = "max" if sign == 1 else "min"
            self.assertAlmostEqual(r[peak+"_s"], 1+lag)
            self.assertAlmostEqual(r[peak+"_strain"]*1e6, sign*140*(1-lag))
            # Integrate the ODE on the window including the pre-shutter state.
            first = sign*140*(math.exp(-.5)-.5)
            last = sign*140*(1-math.exp(-1))**2
            self.assertAlmostEqual(r["mean_strain"]*1e6, (.875*sign*140+first-last)/1.5)
            for key in ("displacement_m", "mid_displacement_m"):
                data[key] = (-np.array(data[key])).tolist()

    def test_initial(self):
        data = case(1)
        result = strain(**data, readout=dict(tau_s=1e12, initial_strain=-1e-6))
        self.assertAlmostEqual(result["readout"]["mean_strain"]*1e6, -1)
        for tau in (0, -1, float("nan")):
            with self.assertRaises(ValueError):
                strain(**data, readout=dict(tau_s=tau))
