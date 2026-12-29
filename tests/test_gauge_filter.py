import math
import unittest

from scipy.integrate import quad

from benchmarks.gauge_channel import request
from os_physics.patch_motion import strain


class Filtered(unittest.TestCase):
    def test_compensated_ramp(self):
        data = request()
        del data["clock_pairs_s"]
        data["window_s"] = [.1,.9]
        for tau in (.01, .799, .8, 2.):
            # A unit ramp minus its first-order response is tau*(1-exp(-t/tau)).
            def exact(t):
                return -.7*tau*math.expm1(-t/tau)
            mean = quad(exact,.1,.9)[0]/.8
            std = math.sqrt(quad(lambda t: (exact(t)-mean)**2,.1,.9,epsabs=1e-20)[0]/.8)
            row = strain(**data, readout=dict(tau_s=tau))["channel"]["filtered"]
            self.assertAlmostEqual(row["mean_m"]*1e6, mean, places=11)
            self.assertAlmostEqual(row["temporal_std_m"]*1e6, std, places=11)
            self.assertAlmostEqual(row["end_m"]*1e6, exact(.9), places=11)

    def test_clock_and_initial(self):
        data = request()
        result = strain(**data, readout=dict(tau_s=.25, initial_strain=30e-6))
        channel = result["channel"]
        self.assertAlmostEqual(channel["mean_m"]*1e6, 0.)
        expected = .2625-.005e6*result["readout"]["mean_strain"]
        self.assertAlmostEqual(channel["filtered"]["mean_m"]*1e6, expected, places=11)
        data["channel"]["strain_gain_m"] = 0.
        row = strain(**data, readout=dict(tau_s=.25))["channel"]
        self.assertAlmostEqual(row["filtered"]["temporal_std_m"]*1e6,
                               row["temporal_std_m"]*1e6, places=11)
