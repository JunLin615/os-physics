from hashlib import sha256
from pathlib import Path
import unittest

from benchmarks import copper


class Copper(unittest.TestCase):
    def test_hahn_observations(self):
        csv = Path(copper.__file__).parent/"data/copper/hahn.csv"
        self.assertEqual(sha256(csv.read_bytes().replace(b"\r\n",b"\n")).hexdigest(),
                         "f8d7be64203df3d974c06e58386b11a036b9e0de7707df613b13a285721a976c")
        t, y = copper.observations()
        self.assertEqual((t[0],y[0]),(24.41,.591))
        cold, middle, hot = copper.study()["gaps"]
        self.assertEqual([g["withheld"] for g in (cold,middle,hot)],[23,34,16])
        self.assertGreater(cold["scores"]["pchip"]["rmse"],cold["scores"]["linear"]["rmse"])

    def test_replicates(self):
        # Training knots (1,2), (3,6) predict 4 for both withheld observations.
        t, y = [2,1,1,2,3], [3,1,3,7,6]
        gap = copper.gap(t,y,2,3)
        self.assertEqual(gap["knots"],2)
        for method in ("linear","pchip"):
            self.assertAlmostEqual(gap["scores"][method]["bias"],-1.)
            self.assertAlmostEqual(gap["scores"][method]["rmse"],5**.5)
        for limits in ((1,2),(2,4),(1.5,2)):
            with self.assertRaises(ValueError):
                copper.gap(t,y,*limits)
