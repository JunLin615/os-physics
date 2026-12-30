from dataclasses import replace
import json
from pathlib import Path
import unittest

import numpy as np
from numpy.polynomial import legendre

from benchmarks.stop_ritz import MODEL
from os_physics import solve
from os_physics._guide_ritz import responses
from os_physics._guide_stress import elastic, metric, tensor


class Poisson(unittest.TestCase):
    def test_compliance_square(self):
        stress = np.array([1.2, -1.7, 2., 2.3, -.1, .3])
        s = stress[:3].sum()
        for nu in (-.8, 0., .25, .49):
            # Apply isotropic compliance directly to the tensor.
            strain = (1+nu)*stress
            strain[:3] -= nu*s
            factors = np.array([1, 1, 1, 2, 2, 2])
            self.assertAlmostEqual(factors @ (strain*stress), factors @ metric(stress, nu)**2)
            pure = metric(np.eye(6)[0], nu)
            self.assertAlmostEqual(pure @ pure, 1.)

    def test_elastic_solution(self):
        # Arbitrary constrained virtual displacement. Recover its symmetric
        # gradient with E=1 and nu=0. Integrate stress:strain independently.
        p = 3
        rng = np.random.default_rng(713)
        v = rng.normal(size=(3, p+1, p+1, p+1))
        v[0, 0] = 0.
        v[1, 1] = 0.
        v[2, :, :, 0] = 0.
        x, w = legendre.leggauss(6)
        volumes = tensor(w, w, w)*MODEL.length*MODEL.width**2/8
        strain = elastic(x, p, v.reshape(3, -1), replace(MODEL, modulus=1.))
        strain[3:] *= 2.
        load = rng.normal(size=(p+1)**2)
        for nu in (-.3, .32, .49):
            model = replace(MODEL, nu=nu)
            coeff, right = responses(p, 1.e-9, model, volume=True)
            u = coeff @ np.r_[1., load]
            stress = elastic(x, p, u.reshape(3, -1), model)
            work = np.sum(strain*stress*volumes)
            self.assertAlmostEqual(work, v.ravel()[right] @ load, places=9)

    def test_installed(self):
        data = json.loads((Path(__file__).parents[1]/"examples/stop_guide.json").read_text())
        for nu in (-1., .5, True):
            with self.assertRaises(ValueError):
                solve(dict(data, nu=nu))
        self.assertGreater(solve(dict(data, nu=.3))["offset_m"][1][0], 0.)
        self.assertLess(solve(dict(data, nu=.49))["offset_m"][1][0], 0.)
