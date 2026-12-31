import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad

from os_physics import etalon, photothermal_return


class Etalon(unittest.TestCase):
    def setUp(self):
        self.job = json.loads((Path(__file__).parents[1]/"studies/etalon.json").read_text())

    def test_series(self):
        self.job["layers"] = [dict(n=1.5,thickness_m=125e-9)]
        row = etalon.solve(**self.job)
        phase = np.exp(2j*np.pi*1.5*.25)
        amplitudes = [.96*phase*(.04*phase**2)**i for i in range(20)]
        self.assertAlmostEqual(sum(amplitudes),complex(*row["transmission"]))
        self.assertAlmostEqual(-.2+.2*phase*sum(amplitudes),complex(*row["reflection"]))
        self.assertEqual(row["absorbed_W"],0.)
        self.assertAlmostEqual(row["imbalance_W"],0.)
        mode = self.job["packet"]["plane"]
        split = photothermal_return.split_return(row["reflected"],dict(
            detector=dict(mode=mode,jones=[[[1,0],[0,0]],[[0,0],[1,0]]])),impedance_ohm=400)
        self.assertAlmostEqual(row["reflected_W"],split["available_W"])

    def test_integrate(self):
        row = etalon.solve(**self.job)
        json.dumps(row,allow_nan=False)
        k = 2*np.pi/500e-9
        for layer,fields in zip(self.job["layers"],row["layers"]):
            d = layer["thickness_m"]
            n = complex(layer["n"],layer.get("k",0))
            a,b = complex(*fields["forward_left"]),complex(*fields["reverse_right"])
            def density(x):
                return abs(a*np.exp(1j*k*n*d*x)+b*np.exp(1j*k*n*d*(1-x)))**2
            heat = .01*k*(n*n).imag*d*quad(density,0,1,limit=200)[0]
            self.assertAlmostEqual(fields["absorbed_W"],heat,places=12)
        self.assertLess(abs(row["imbalance_W"]),1e-15)
        self.assertAlmostEqual(row["incident_W"],.01)
        self.job["layers"][0]["k"] = -1.
        with self.assertRaisesRegex(ValueError,"nonnegative"):
            etalon.solve(**self.job)

    def test_opaque(self):
        self.job["layers"] = [dict(n=2.,k=1.,thickness_m=.01)]
        row = etalon.solve(**self.job)
        self.assertAlmostEqual(row["reflected_W"],.002)
        self.assertAlmostEqual(row["absorbed_W"],.008)
        self.assertEqual(row["transmitted_W"],0.)
