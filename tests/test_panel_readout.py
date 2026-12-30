import unittest

import numpy as np

from benchmarks.panel_patch import response
from benchmarks.panel_volume import model, step
from benchmarks.panel_readout import admittance, discrete


class Readout(unittest.TestCase):
    def test_lead(self):
        self.assertAlmostEqual(discrete(0., .002, 32), .01)
        for s in (1., 20+200j, 1.e4+1.e3j):
            target = admittance(s, .002)
            errors = [abs(discrete(s, .002, n)-target) for n in (16, 32, 64)]
            self.assertLess(errors[2], errors[1]/3)
            self.assertLess(errors[1], errors[0]/3)

    def test_decoupled_bead(self):
        # No patch conductance. Constant 0.1 W heats a bead cooled by
        # the massless lead. Equal thermal and readout time constants.
        tau = .00205/.01
        f = response(8, 4, (0., .5), to_bead=1., contact_W_m2K=0.,
                     wire_J_K=0., lag_s=tau)
        g = model(2, 4, 4, h=0., bead=1., rejected=0., wire_J_K=0., lag_s=tau)
        for t in (.005, .1, .2):
            ref = 10*(1-(1+t/tau)*np.exp(-t/tau))
            for transform in (f, g):
                self.assertAlmostEqual(step(transform, t), ref, places=9)

    def test_wire_storage(self):
        s = 100+200j
        f = response(8, 4, (0., .5), to_bead=1., contact_W_m2K=0., wire_J_K=.002)
        g = model(2, 4, 4, h=0., bead=1., rejected=0., wire_J_K=.002, cells=256)
        self.assertLess(abs(g(s)/f(s)-1), 1.e-5)
        with self.assertRaises(ValueError):
            model(2, 4, 4, lag_s=-1.)
        with self.assertRaises(ValueError):
            response(8, 4, (0., .5), wire_J_K=np.nan)
