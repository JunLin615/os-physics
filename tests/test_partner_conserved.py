import json
from pathlib import Path
import unittest

import mpmath as mp
import numpy as np

from benchmarks.shoe_partner_conserved import audit, changes


class Conserved(unittest.TestCase):
    def test_repeated_and_close(self):
        u = np.ones((1,4))
        m = np.zeros((5,4))
        m[0] = [1.,3.,-1.,2.]
        m[4,0] = 1.
        a = np.array([0.,-1.,-1.,-20.])
        b = np.array([0.,-1.,-1.-2**-48,-20.])
        n = m.copy()
        n[0,1:3] = [4.,-2.]
        delta = changes((a,u,m),(b,u,n))
        self.assertEqual(delta[4],0)
        self.assertLess(float(delta[0]),1e-13)
        with mp.workdps(80):
            for j in range(129):
                def value(z,w):
                    return sum(mp.mpf(x)*mp.exp(mp.mpf(y)*j/128) for x,y in zip(w[0],z))
                self.assertLessEqual(abs(value(a,m)-value(b,n)),
                                     mp.mpf(delta[0].numerator)/delta[0].denominator)
        n[4,1] = 1e-30
        with self.assertRaisesRegex(ValueError,"unit mode"):
            changes((a,u,m),(b,u,n))

    def test_frozen(self):
        source = Path(__file__).parents[1]/"benchmarks/data/shoe_partner_reset.json"
        rows = json.loads(source.read_text())["corrected"]
        result = audit(rows,[1,1,1],[0,0,0,1])
        self.assertEqual(result["unit_storage_count"],80)
        self.assertEqual(result["local_change_upper_K"][:3],[[0]*4]*3)
        self.assertLess(max(result["local_change_upper_K"][-1]),1e-6)
